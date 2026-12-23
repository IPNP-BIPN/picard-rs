//! The two records of a template found by their name, on threads that have a stretch of the file
//! each.
//!
//! Most mates are near each other in a sorted file, so that a thread finds them in what it has. What
//! still waits at the end of a stretch goes to a table of all, in the order of the stretches.

use std::hash::BuildHasher;

use hashbrown::hash_table::{Entry, HashTable};

/// What is kept of the records that wait for the next one of their name, one of a name at most: the
/// next one takes it out.
pub struct Mates<T> {
    hasher: foldhash::quality::FixedState,
    waiting: HashTable<Waiting<T>>,
    /// The names met since the last [`Self::take`], by their hashes.
    met: Vec<u64>,
    /// Names done with, for their room.
    spare: Vec<String>,
}

struct Waiting<T> {
    hash: u64,
    name: String,
    kept: T,
}

impl<T> Default for Mates<T> {
    fn default() -> Self {
        Mates {
            hasher: Default::default(),
            waiting: HashTable::new(),
            met: Vec::new(),
            spare: Vec::new(),
        }
    }
}

impl<T> Mates<T> {
    /// What waits under `name`, or else what `kept` makes is to wait there.
    pub fn meet(&mut self, name: &str, kept: impl FnOnce() -> T) -> Option<T> {
        let hash = self.hasher.hash_one(name);
        let same = |waits: &Waiting<T>| waits.hash == hash && waits.name == *name;
        match self.waiting.entry(hash, same, |waits| waits.hash) {
            Entry::Occupied(waits) => {
                let (waits, _) = waits.remove();
                self.met.push(hash);
                self.spare.push(waits.name);
                Some(waits.kept)
            }
            Entry::Vacant(place) => {
                let mut held = self.spare.pop().unwrap_or_default();
                held.clear();
                held.push_str(name);
                place.insert(Waiting {
                    hash,
                    name: held,
                    kept: kept(),
                });
                None
            }
        }
    }

    /// Takes what waits after the stretch that comes next in the file, and hands `met` the two of
    /// each name whose first waited here. `false` where a name waits here that the stretch has had
    /// two of: they were not each other's.
    pub fn take(&mut self, stretch: &mut Mates<T>, mut met: impl FnMut(&str, T, T)) -> bool {
        let waits = |hash: u64| {
            let same = |waits: &Waiting<T>| waits.hash == hash;
            self.waiting.find(hash, same).is_some()
        };
        if stretch.met.drain(..).any(waits) {
            return false;
        }
        for second in stretch.waiting.drain() {
            let same = |waits: &Waiting<T>| waits.hash == second.hash && waits.name == second.name;
            match (self.waiting).entry(second.hash, same, |waits| waits.hash) {
                Entry::Occupied(first) => {
                    let (first, _) = first.remove();
                    met(&second.name, first.kept, second.kept);
                    stretch.spare.extend([first.name, second.name]);
                }
                Entry::Vacant(place) => {
                    place.insert(second);
                }
            }
        }
        true
    }

    /// How many wait.
    pub fn len(&self) -> usize {
        self.waiting.len()
    }

    pub fn is_empty(&self) -> bool {
        self.waiting.is_empty()
    }

    /// The names of those that wait, and what is kept of them, in no order.
    pub fn into_waiting(self) -> impl Iterator<Item = (String, T)> {
        self.waiting
            .into_iter()
            .map(|waits| (waits.name, waits.kept))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// The pairs of a file, and what is left, by stretches of `length`; `None` where that ends it.
    fn by_stretches(names: &[u32], length: usize) -> Option<(Vec<[usize; 2]>, Vec<usize>)> {
        let mut threads = [(); 3].map(|()| Mates::default());
        let (mut all, mut pairs) = (Mates::default(), Vec::new());
        for (n, stretch) in names.chunks(length).enumerate() {
            let own = &mut threads[n * 7 % 3];
            for (i, name) in stretch.iter().enumerate() {
                let at = n * length + i;
                pairs.extend(own.meet(&name.to_string(), || at).map(|first| [first, at]));
            }
            if !all.take(own, |_, first, second| pairs.push([first, second])) {
                return None;
            }
        }
        pairs.sort_unstable();
        let mut left: Vec<usize> = all.into_waiting().map(|(_, at)| at).collect();
        left.sort_unstable();
        Some((pairs, left))
    }

    #[test]
    fn stretches_find_the_mates_that_a_table_of_all_finds() {
        let mut x = 5u32;
        let mut next = |n: usize| {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            x as usize % n
        };
        for recurring in [0, 40] {
            let mut names: Vec<u32> = (0..6000).map(|i| i / 2).collect();
            for i in 0..names.len() {
                let near = if next(20) == 0 { 6000 } else { 50 };
                names.swap(i, (i + next(near)).min(5999));
            }
            (0..100).for_each(|i| names[next(6000)] = 10_000 + i);
            (0..recurring).for_each(|_| names[next(6000)] = names[next(6000)]);

            let (mut waiting, mut pairs) = (HashMap::new(), Vec::new());
            for (at, name) in names.iter().enumerate() {
                match waiting.remove(name) {
                    Some(first) => pairs.push([first, at]),
                    None => {
                        waiting.insert(name, at);
                    }
                }
            }
            pairs.sort_unstable();
            let mut left: Vec<usize> = waiting.into_values().collect();
            left.sort_unstable();
            for length in [1, 2, 64, 1000, 6000] {
                match by_stretches(&names, length) {
                    Some(found) => assert!(found == (pairs.clone(), left.clone()), "{length}"),
                    None => assert!(recurring > 0 && length > 1),
                }
            }
        }
    }
}
