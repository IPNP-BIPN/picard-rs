//! `java.util.HashMap`'s iteration order, for the reports that are written in it.
//!
//! A Java `HashMap` iterates its buckets in index order and each bucket in insertion order, so the
//! order it hands out is deterministic, reproducible, and nothing like insertion order overall. It
//! reaches an output whenever a tool loops over a map to write: `SamFileValidator` keeps the reads
//! still waiting for a mate in a `HashMap<String, PairEndInfo>` and reports the leftovers by
//! iterating it, so `ValidateSamFile`'s `MATE_NOT_FOUND` lines come out in bucket order. The names
//! are the same either way; the ORDER is the file, and a report in a different order is a different
//! file.
//!
//! What is reproduced here is the whole of what decides that order:
//!
//! * `String.hashCode`, `h = 31 * h + c` over UTF-16 code units, wrapping at 32 bits;
//! * `HashMap.hash`, which spreads the high bits down: `h ^ (h >>> 16)`;
//! * the table: 16 buckets to start, doubling when the size passes three quarters of the capacity,
//!   and NEVER shrinking, so a map that grew and emptied keeps the width it reached;
//! * `resize`'s split, which preserves each bucket's relative order: an entry stays at `j` or moves
//!   to `j + oldCapacity` depending on one bit, and the two lists keep the order they had;
//! * a crowded bucket, which doubles a small table and becomes a tree in a wide one.
//!
//! `java_hash_table.rs` has the table; this file has the keys, their hashes and the map.
//!
//! # Why not the obvious Rust
//!
//! Rust's `std::collections::HashMap` seeds its hasher randomly per process, so its iteration order
//! is not even stable between two runs of the same binary, let alone equal to Java's. An
//! insertion-ordered or sorted map would be stable but would still be a different order. The only
//! way to get Java's order is to rebuild the table Java builds, which is what this file does.
//!
//! # Reading this file without reading Rust
//!
//! - `&str` is a borrowed, read-only string; Rust strings are UTF-8 bytes, not UTF-16 like Java's,
//!   which is why the hash re-encodes before it hashes.
//! - `wrapping_mul` and `wrapping_add` are Java's `int` `*` and `+`: they wrap on overflow. Plain
//!   `*` and `+` in Rust panic on overflow in a debug build, so Java's arithmetic has to be asked
//!   for by name.
//! - `x as u32` reinterprets the 32 bits of an `i32` as unsigned; `>>` on a `u32` shifts in zeros,
//!   which is Java's `>>>`.
//! - `JavaHashMap<V>` is generic over the value type, like Java's `HashMap<String, V>`.
//! - `Option<V>` is "a value or nothing", Java's nullable return made explicit; `?` after an
//!   `Option` returns `None` from the function at once when there is nothing.
//! - A body's last expression, written without `;`, is its return value.

use crate::java_hash_table::{spread, Link, Table};

/// `java.lang.String.hashCode`, over UTF-16 code units.
///
/// `encode_utf16` yields the same 16-bit `char` values a Java `String` holds, so a name outside
/// ASCII hashes as it does in Java. Hashing the UTF-8 bytes of the `&str` would agree only on
/// ASCII. Also called on its own by `fingerprint.rs` and `crosscheck_run.rs`.
pub fn string_hash_code(s: &str) -> i32 {
    let mut h: i32 = 0;
    for unit in s.encode_utf16() {
        h = h.wrapping_mul(31).wrapping_add(unit as i32);
    }
    h
}

/// A `java.util.HashMap<String, V>`, kept only for the order it iterates in.
///
/// `table` is Java's bucket array: one list per bucket, holding that bucket's entries, here pairs
/// of key and value, in the order Java iterates them. An empty `table` is Java's not-yet-allocated
/// `table == null`. Lookups walk a bucket comparing keys, as Java walks a chain.
pub struct JavaHashMap<V> {
    table: Table<(String, V)>,
}

impl<V> Default for JavaHashMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V> JavaHashMap<V> {
    /// An empty map. Java allocates the table lazily at the first put, with 16 buckets.
    pub fn new() -> Self {
        JavaHashMap {
            table: Table::new(0),
        }
    }

    /// Java's `size`: the entry count, which the growth threshold is tested against.
    pub fn len(&self) -> usize {
        self.table.size
    }

    pub fn is_empty(&self) -> bool {
        self.table.size == 0
    }

    /// Where a key is: its bucket and its place in it, or `None`, which is also the answer of a
    /// map that has no table yet. The caller has hashed the key, once for the search and the
    /// insertion.
    fn find(&self, hash: u32, key: &str) -> Option<(usize, usize)> {
        if self.table.buckets.is_empty() {
            return None;
        }
        let index = self.table.index(hash);
        // `position` is the index of the first matching entry, or `None`; the `?` returns `None`
        // from `find` when the key is not in its bucket. Most entries of a bucket are told apart
        // by their hashes, so a name is read only where it is most likely the one asked for.
        let entries = &self.table.buckets[index].entries;
        let at = entries
            .iter()
            .position(|e| e.hash == hash && e.item.0 == key)?;
        Some((index, at))
    }

    /// `HashMap.put`: replace in place when the key is there, else append to the bucket's tail and
    /// grow the table if the size has passed the threshold.
    ///
    /// The threshold is `capacity * 3 / 4`, Java's load factor being 0.75: sixteen buckets double
    /// at the thirteenth entry. A replaced value keeps its entry's place in the bucket. Used where
    /// the reference calls `put`, `ValidateSamFile`'s map of reads waiting for a mate among them.
    pub fn put(&mut self, key: &str, value: V) {
        // The table is told the hash rather than the key: it serves sets of anything.
        let hash = spread(string_hash_code(key));
        // `if let Some(..) = ...` runs the block only when the search found an entry; `item.1` is
        // the pair's second field, the value.
        if let Some((index, at)) = self.find(hash, key) {
            self.table.buckets[index].entries[at].item.1 = value;
            return;
        }
        self.table.link(hash, (key.to_string(), value), Link::Put);
    }

    /// `HashMap.computeIfAbsent` for a key that is not there: the new node goes at the HEAD of its
    /// bucket, not the tail as `put` appends it, and the table is grown BEFORE the insertion, when
    /// the size already exceeds the threshold, not after it as `put` does. The two differ in the
    /// order a bucket iterates in, which is the order a report written from the map comes out in.
    ///
    /// A key already present is left as it is, as `computeIfAbsent` returns the existing value
    /// without calling the function, though a table past its threshold still grows. Used where the
    /// reference fills its map with `computeIfAbsent`: the per-sample details of
    /// AccumulateVariantCallingMetrics and the UMI and library maps of
    /// UmiAwareMarkDuplicatesWithMateCigar.
    pub fn insert_front_if_absent(&mut self, key: &str, value: V) {
        let hash = spread(string_hash_code(key));
        if self.find(hash, key).is_some() {
            if self.table.too_full() {
                self.table.grow();
            }
            return;
        }
        self.table
            .link(hash, (key.to_string(), value), Link::Compute);
    }

    /// `HashMap.remove`. The table keeps its width: Java never shrinks one.
    ///
    /// The entry is unlinked from its bucket and the others keep their order, as Java's unlinking
    /// of a chain node does. `None` when the key is absent, Java's `null`.
    pub fn remove(&mut self, key: &str) -> Option<V> {
        let (index, at) = self.find(spread(string_hash_code(key)), key)?;
        self.table.size -= 1;
        // `.1` is the pair's second field, the value; its key is dropped here.
        Some(self.table.buckets[index].remove(at).1)
    }

    pub fn contains_key(&self, key: &str) -> bool {
        self.find(spread(string_hash_code(key)), key).is_some()
    }

    /// The map's entries in ITERATION order: buckets by index, each bucket in insertion order
    /// unless it is crowded.
    ///
    /// The order of Java's `entrySet().iterator()`: the bucket array from index 0, each bucket
    /// head to tail. `impl Iterator` returns a lazy sequence, like a Java `Iterator`, without
    /// naming its type.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &V)> {
        self.table.iter().map(|(key, value)| (key.as_str(), value))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The hashes are Java's `String.hashCode`, each of which can be checked by hand from
    /// `h = 31 * h + c`.
    #[test]
    fn string_hash_code_matches_java() {
        assert_eq!(string_hash_code(""), 0);
        assert_eq!(string_hash_code("a"), 97);
        assert_eq!(string_hash_code("Aa"), 2112);
        assert_eq!(string_hash_code("BB"), 2112); // the classic collision
        assert_eq!(string_hash_code("hello"), 99162322);
    }

    /// Eight keys in a table of sixteen, iterated in bucket order rather than insertion order.
    #[test]
    fn iteration_is_bucket_order_not_insertion_order() {
        let mut map = JavaHashMap::new();
        for i in 0..8 {
            map.put(&format!("key{i}"), i);
        }
        let seen: Vec<&str> = map.iter().map(|(k, _)| k).collect();
        let inserted: Vec<String> = (0..8).map(|i| format!("key{i}")).collect();
        assert_eq!(seen.len(), inserted.len());
        assert_ne!(
            seen,
            inserted.iter().map(String::as_str).collect::<Vec<_>>(),
            "these keys do not land in insertion order, which is the point"
        );
    }

    #[test]
    fn a_removed_key_is_gone_and_the_table_keeps_its_width() {
        let mut map = JavaHashMap::new();
        for i in 0..20 {
            map.put(&format!("k{i}"), i);
        }
        assert_eq!(map.len(), 20);
        assert_eq!(map.remove("k7"), Some(7));
        assert_eq!(map.remove("k7"), None);
        assert_eq!(map.len(), 19);
        assert!(!map.contains_key("k7"));
        assert!(map.contains_key("k8"));
    }
}
