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
//!   to `j + oldCapacity` depending on one bit, and the two lists keep the order they had.
//!
//! * a crowded bucket, which no spread hash rules out: read groups of one flowcell, whose names
//!   differ by a digit, put nine of twenty-five in one. A chain that `put` makes nine long, or
//!   `computeIfAbsent` eight, doubles a table of fewer than 64 buckets at once. In a wider table
//!   the bucket becomes a red-black tree ordered by hash. It still iterates as a list, with two
//!   rules: the tree's root comes first, and an entry added later comes right after the entry it
//!   is hung from. When the table doubles, each half keeps its order; a half of six or fewer is a
//!   chain again, and a larger one is made into a tree of its own.
//!
//! The JDK is GPL2, so nothing here transcribes its source: the behaviour above is named, not
//! quoted, and the tree is the textbook one (Cormen et al., *Introduction to Algorithms*, 13.3).
//! The rules for crowded buckets are checked against orders Java 17 printed: the test below, and
//! the 48 crosschecks of Picard's own tests whose read groups are listed in this order.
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

/// `HashMap.hash`: a key's hash code with its high half folded down.
///
/// Computed as unsigned so that `>>` is Java's `>>>`; the bits are the same as Java's `int`.
fn spread(hash_code: i32) -> u32 {
    let h = hash_code as u32;
    h ^ (h >> 16)
}

/// No parent, or no child, in a [`Tree`].
const NONE: usize = usize::MAX;

/// A crowded bucket's red-black tree, ordered by spread hash compared as Java's signed `int`.
///
/// Only two facts about it reach an iteration order: which entry is the root, and which entry a
/// new one is hung from. Nodes live in a `Vec` and name each other by index, where Java has
/// references.
///
/// shortcut: two entries of one bucket with the same 32-bit hash are taken in the order they came,
/// where Java asks `compareTo`, or the objects' identities; compare the keys if a report shows it.
struct Tree {
    nodes: Vec<Node>,
    root: usize,
}

/// A node: the entry it stands for ([`Entry::number`]) and its place in the tree. `children[0]` is
/// the left child, `children[1]` the right, so that one body serves both of the textbook's mirror
/// cases.
struct Node {
    hash: i32,
    number: usize,
    parent: usize,
    children: [usize; 2],
    red: bool,
}

impl Tree {
    fn new() -> Self {
        Tree {
            nodes: Vec::new(),
            root: NONE,
        }
    }

    /// Adds an entry, rebalances, and returns the entry it was hung from before the rebalancing,
    /// `None` for the first.
    fn insert(&mut self, hash: u32, number: usize) -> Option<usize> {
        let hash = hash as i32;
        let (mut parent, mut at, mut side) = (NONE, self.root, 0);
        while at != NONE {
            parent = at;
            side = usize::from(self.nodes[at].hash <= hash);
            at = self.nodes[at].children[side];
        }
        let mut node = self.nodes.len();
        self.nodes.push(Node {
            hash,
            number,
            parent,
            children: [NONE; 2],
            red: true,
        });
        if parent == NONE {
            self.root = node;
        } else {
            self.nodes[parent].children[side] = node;
        }
        let hung_from = self.nodes.get(parent).map(|p| p.number);
        // A red node may not have a red parent: recolour and climb while the uncle is red, else
        // one or two rotations end it. A red parent is never the root, so it has a parent.
        loop {
            let mut parent = self.nodes[node].parent;
            if parent == NONE || !self.nodes[parent].red {
                break;
            }
            let grandparent = self.nodes[parent].parent;
            let side = usize::from(self.nodes[grandparent].children[1] == parent);
            let uncle = self.nodes[grandparent].children[1 - side];
            self.nodes[grandparent].red = true;
            if uncle != NONE && self.nodes[uncle].red {
                self.nodes[parent].red = false;
                self.nodes[uncle].red = false;
                node = grandparent;
                continue;
            }
            if self.nodes[parent].children[1 - side] == node {
                self.rotate(parent, side);
                parent = node;
            }
            self.nodes[parent].red = false;
            self.rotate(grandparent, 1 - side);
            break;
        }
        let root = self.root;
        self.nodes[root].red = false;
        hung_from
    }

    /// Moves `at` down to its `side` and its other child up into its place.
    fn rotate(&mut self, at: usize, side: usize) {
        let up = self.nodes[at].children[1 - side];
        let between = self.nodes[up].children[side];
        self.nodes[at].children[1 - side] = between;
        if between != NONE {
            self.nodes[between].parent = at;
        }
        let above = self.nodes[at].parent;
        self.nodes[up].parent = above;
        if above == NONE {
            self.root = up;
        } else {
            let place = usize::from(self.nodes[above].children[1] == at);
            self.nodes[above].children[place] = up;
        }
        self.nodes[up].children[side] = at;
        self.nodes[at].parent = up;
    }
}

/// One entry of a bucket: its spread hash, the number it was linked under, which its tree knows it
/// by, and what it carries.
struct Entry<T> {
    hash: u32,
    number: usize,
    item: T,
}

/// One bucket: its entries in the order it iterates in, and their tree once it is crowded.
struct Bucket<T> {
    entries: Vec<Entry<T>>,
    tree: Option<Box<Tree>>,
}

impl<T> Bucket<T> {
    fn empty() -> Self {
        Bucket {
            entries: Vec::new(),
            tree: None,
        }
    }

    /// Makes the tree of the entries, taken in the order they are listed in.
    fn plant(&mut self) {
        let mut tree = Tree::new();
        for entry in &self.entries {
            tree.insert(entry.hash, entry.number);
        }
        self.tree = Some(Box::new(tree));
        self.root_first();
    }

    /// Lists the tree's root first, the others keeping their order.
    fn root_first(&mut self) {
        if let Some(tree) = &self.tree {
            let root = tree.nodes[tree.root].number;
            let at = self.position(root);
            // Turns the listing up to the root by one: the root comes first, the rest move along.
            self.entries[..=at].rotate_right(1);
        }
    }

    fn position(&self, number: usize) -> usize {
        self.entries
            .iter()
            .position(|e| e.number == number)
            .expect("a tree holds its bucket's entries")
    }
}

/// A `HashMap`'s table: what decides the order it iterates in, whatever it holds. `linked` counts
/// the entries ever linked, for [`Entry::number`]; `size` is Java's.
struct Table<T> {
    buckets: Vec<Bucket<T>>,
    size: usize,
    linked: usize,
}

/// The two ways the reference adds a key that is not there: `put` links it last in its bucket and
/// then grows a table that is too full, `computeIfAbsent` grows it first and links the key first.
#[derive(Clone, Copy, PartialEq)]
enum Link {
    Put,
    Compute,
}

impl<T> Table<T> {
    fn new(buckets: usize) -> Self {
        Table {
            buckets: (0..buckets).map(|_| Bucket::empty()).collect(),
            size: 0,
            linked: 0,
        }
    }

    /// The bucket a key falls in: `(n - 1) & hash`, which for a power-of-two width `n` keeps the
    /// hash's low bits. Only called once the table is allocated.
    fn index(&self, hash: u32) -> usize {
        hash as usize & (self.buckets.len() - 1)
    }

    /// Whether the size has passed the threshold, `capacity * 3 / 4`: Java's load factor is 0.75
    /// and its threshold starts at 12 for 16 buckets and doubles with the table, so integer
    /// arithmetic gives the same number at every width.
    fn too_full(&self) -> bool {
        self.size > self.buckets.len() * 3 / 4
    }

    /// Adds an entry the table does not hold.
    fn link(&mut self, hash: u32, item: T, how: Link) {
        // The first insertion allocates the sixteen buckets, as Java's first `resize` does.
        if self.buckets.is_empty() {
            *self = Table::new(16);
        }
        if how == Link::Compute && self.too_full() {
            self.grow();
        }
        let number = self.linked;
        self.linked += 1;
        let entry = Entry { hash, number, item };
        let index = self.index(hash);
        let bucket = &mut self.buckets[index];
        if let Some(tree) = &mut bucket.tree {
            let parent = tree.insert(hash, number).expect("a tree has a root");
            let after = bucket.position(parent) + 1;
            bucket.entries.insert(after, entry);
            bucket.root_first();
        } else {
            // `insert(0, ..)` puts the entry first and shifts the rest along, keeping their order.
            let longest = match how {
                Link::Put => {
                    bucket.entries.push(entry);
                    8
                }
                Link::Compute => {
                    bucket.entries.insert(0, entry);
                    7
                }
            };
            if bucket.entries.len() > longest {
                if self.buckets.len() < 64 {
                    self.grow();
                } else {
                    self.buckets[index].plant();
                }
            }
        }
        self.size += 1;
        if how == Link::Put && self.too_full() {
            self.grow();
        }
    }

    /// `resize`: double the table and split each bucket in two, preserving relative order.
    ///
    /// Each old bucket `j` is walked in order and each entry appended to `j` or `j + oldCap` of
    /// the new table, so the entries that land together keep the order they had, as they do in
    /// Java's split.
    fn grow(&mut self) {
        let old = self.buckets.len();
        let mut grown: Vec<Bucket<T>> = (0..old * 2).map(|_| Bucket::empty()).collect();
        // `std::mem::take` moves the old table out and leaves an empty one in its place, so its
        // entries can be moved into `grown` rather than copied; `into_iter` consumes the buckets
        // and `enumerate` pairs each with its index `j`.
        for (j, bucket) in std::mem::take(&mut self.buckets).into_iter().enumerate() {
            for entry in bucket.entries {
                // `(e.hash & oldCap) == 0` keeps the entry where it was; otherwise it moves by
                // exactly the old capacity.
                let high = entry.hash as usize & old != 0;
                grown[if high { j + old } else { j }].entries.push(entry);
            }
            // A tree that did not split is kept as it is.
            let mut whole = bucket.tree;
            if whole.is_some() {
                let split = !grown[j].entries.is_empty() && !grown[j + old].entries.is_empty();
                for half in [j, j + old] {
                    if grown[half].entries.len() > 6 {
                        if split {
                            grown[half].plant();
                        } else {
                            grown[half].tree = whole.take();
                        }
                    }
                }
            }
        }
        self.buckets = grown;
    }

    fn into_order(self) -> Vec<T> {
        self.buckets
            .into_iter()
            .flat_map(|bucket| bucket.entries.into_iter().map(|entry| entry.item))
            .collect()
    }
}

/// The order a `HashMap` or a `HashSet` iterates in, given its distinct keys' hash codes in the
/// order they were put in and the power of two its table starts at, 16 unless the reference says.
pub fn order_of_puts<T>(items: impl IntoIterator<Item = (i32, T)>, buckets: usize) -> Vec<T> {
    let mut table = Table::new(buckets);
    for (hash_code, item) in items {
        table.link(spread(hash_code), item, Link::Put);
    }
    table.into_order()
}

/// [`order_of_puts`] for a map filled by `computeIfAbsent`, as `Collectors.groupingBy` fills its
/// own.
pub fn order_of_computes<T>(items: impl IntoIterator<Item = (i32, T)>) -> Vec<T> {
    let mut table = Table::new(16);
    for (hash_code, item) in items {
        table.link(spread(hash_code), item, Link::Compute);
    }
    table.into_order()
}

/// A `java.util.HashMap<String, V>`, kept only for the order it iterates in.
///
/// An empty `table` is Java's not-yet-allocated `table == null`. Lookups walk a bucket comparing
/// keys, as Java walks a chain.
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

    pub fn len(&self) -> usize {
        self.table.size
    }

    pub fn is_empty(&self) -> bool {
        self.table.size == 0
    }

    /// Where a key is: its bucket and its place in it, or `None`.
    fn find(&self, key: &str) -> Option<(usize, usize)> {
        if self.table.buckets.is_empty() {
            return None;
        }
        let index = self.table.index(spread(string_hash_code(key)));
        // `position` is the index of the first matching entry, or `None`; the `?` returns `None`
        // from `find` when the key is not in its bucket.
        let at = self.table.buckets[index]
            .entries
            .iter()
            .position(|e| e.item.0 == key)?;
        Some((index, at))
    }

    /// `HashMap.put`: replace in place when the key is there, else append to the bucket's tail and
    /// grow the table if the size has passed the threshold.
    ///
    /// A replaced value keeps its entry's place in the bucket. Used where the reference calls
    /// `put`, `ValidateSamFile`'s map of reads waiting for a mate among them.
    pub fn put(&mut self, key: &str, value: V) {
        // `if let Some(..) = ...` runs the block only when the search found an entry; `item.1` is
        // the pair's second field, the value.
        if let Some((index, at)) = self.find(key) {
            self.table.buckets[index].entries[at].item.1 = value;
            return;
        }
        let hash = spread(string_hash_code(key));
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
        if self.find(key).is_some() {
            if self.table.too_full() {
                self.table.grow();
            }
            return;
        }
        let hash = spread(string_hash_code(key));
        self.table
            .link(hash, (key.to_string(), value), Link::Compute);
    }

    /// `HashMap.remove`. The table keeps its width: Java never shrinks one.
    ///
    /// The entry is unlinked from its bucket and the others keep their order, as Java's unlinking
    /// of a chain node does. `None` when the key is absent, Java's `null`.
    ///
    /// shortcut: what is left of a crowded bucket is made into a tree again, where Java takes one
    /// node out of the tree it has; port the deletion if a map that shrinks shows another order.
    pub fn remove(&mut self, key: &str) -> Option<V> {
        let (index, at) = self.find(key)?;
        self.table.size -= 1;
        let bucket = &mut self.table.buckets[index];
        let removed = bucket.entries.remove(at);
        if bucket.tree.take().is_some() && bucket.entries.len() > 6 {
            bucket.plant();
        }
        Some(removed.item.1)
    }

    pub fn contains_key(&self, key: &str) -> bool {
        self.find(key).is_some()
    }

    /// The map's entries in ITERATION order: buckets by index, each bucket in insertion order
    /// unless it is crowded.
    ///
    /// The order of Java's `entrySet().iterator()`: the bucket array from index 0, each bucket
    /// head to tail. `impl Iterator` returns a lazy sequence, like a Java `Iterator`, without
    /// naming its type; `flat_map` is a stream's `flatMap`, joining the buckets end to end.
    pub fn iter(&self) -> impl Iterator<Item = (&str, &V)> {
        self.table.buckets.iter().flat_map(|bucket| {
            bucket
                .entries
                .iter()
                .map(|e| (e.item.0.as_str(), &e.item.1))
        })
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

    /// The first `count` names `q<number>` that share a bucket in a table of 64, as numbers.
    fn crowded(count: usize) -> Vec<(i32, String)> {
        (0..)
            .map(|number| (string_hash_code(&format!("q{number}")), number.to_string()))
            .filter(|(hash_code, _)| spread(*hash_code) & 63 == 5)
            .take(count)
            .collect()
    }

    // What Java 17.0.19 prints for them: `HashSet.add` one after another, then
    // `Collectors.groupingBy`. The bucket doubles the table twice, is a tree from the eleventh
    // name (the tenth for `groupingBy`), and splits into two trees past the forty-eighth.
    const JAVA_PUT_9: &str = "909 1060 1082 1181 1280 2050 2072 2094 2171";
    const JAVA_PUT_48: &str = "2171 1280 909 1060 1082 1181 2050 2072 2094 2193 2391 3106 3128 3007 3304 3326 3348 3205 3249 3403 3447 3645 3689 3942 3887 3920 3667 3700 3766 3788 3821 3843 3865 3744 3722 3469 3425 3502 3524 3568 3546 3601 3623 3227 3029 2490 2270 2292";
    const JAVA_PUT_60: &str = "3348 2171 1280 1082 2050 2094 3106 3304 3942 3986 4118 4316 4514 4437 4239 3667 3700 3788 3821 3865 3744 3469 3425 3502 3546 3623 3227 3029 2490 2292 3007 909 1060 1181 2072 2193 2391 3128 3326 3205 3249 3403 3447 3645 3689 3887 4019 4217 4338 4459 4415 3964 3920 3766 3843 3722 3524 3568 3601 2270";
    const JAVA_COMPUTE_48: &str = "2490 2094 2193 2391 3106 3128 3007 3304 3326 3348 3205 3249 3403 3447 3645 3689 3942 3887 3920 3667 3700 3766 3788 3821 3843 3865 3744 3722 3469 3425 3502 3524 3568 3546 3601 3623 3227 3029 2171 2072 2270 2292 2050 1280 1181 1082 1060 909";
    const JAVA_COMPUTE_60: &str = "3304 2490 2094 3106 3348 3942 3986 4118 4316 4514 4437 4239 3667 3700 3788 3821 3865 3744 3469 3425 3502 3546 3623 3227 3029 2171 2292 2050 1280 1082 3403 3007 2193 2391 3128 3326 3205 3249 3447 3645 3689 3887 4019 4217 4338 4459 4415 3964 3920 3766 3843 3722 3524 3568 3601 2072 2270 1181 1060 909";

    #[test]
    fn a_crowded_bucket_iterates_as_javas_does() {
        assert_eq!(order_of_puts(crowded(9), 16).join(" "), JAVA_PUT_9);
        assert_eq!(order_of_puts(crowded(48), 16).join(" "), JAVA_PUT_48);
        assert_eq!(order_of_puts(crowded(60), 16).join(" "), JAVA_PUT_60);
        assert_eq!(order_of_computes(crowded(48)).join(" "), JAVA_COMPUTE_48);
        assert_eq!(order_of_computes(crowded(60)).join(" "), JAVA_COMPUTE_60);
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
