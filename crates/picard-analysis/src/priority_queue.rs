//! The order in which `java.util.PriorityQueue` hands back elements its comparator calls equal.
//!
//! The Java class documents itself as a binary heap, and a binary heap does not keep equal elements
//! in insertion order: which of two equal elements comes out first depends on where each one sits
//! in the array. MergeVcfs and MergeSamFiles both merge their inputs through such a queue, so a tie
//! between two inputs reaches the output in the heap's order. This module is the textbook
//! array-backed binary min-heap (Williams 1964; Cormen et al., *Introduction to Algorithms*,
//! chapter 6), written from the behaviour recorded in decision 0016, whose tie rules are:
//!
//! - The children of index `i` are `2i + 1` and `2i + 2`.
//! - Push appends and, while the element is strictly less than its parent, swaps it upward. It
//!   stops at a parent it is equal to.
//! - Pop takes the root, moves the last element to the root and then moves it down: the smaller
//!   child is the left one unless the left is strictly greater than the right, and the element
//!   swaps with that child only while it is strictly greater than it.

use std::cmp::Ordering;

/// A binary min-heap with the tie rules of `java.util.PriorityQueue`'s `offer` and `poll`.
///
/// The comparator is passed to each call rather than stored. Both callers compare queued input
/// numbers by looking up each input's next record, and they change those records between calls,
/// which a stored comparator borrowing them would not allow. The comparator may fail (a Java
/// comparator can throw); the first failure is returned and the caller stops, as the Java tool
/// does, so the queue is not used again after an error.
#[derive(Debug, Clone)]
pub struct PriorityQueue<T> {
    /// The heap in level order: index 0 is the smallest element.
    items: Vec<T>,
}

impl<T> PriorityQueue<T> {
    pub fn new() -> Self {
        PriorityQueue { items: Vec::new() }
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// `offer`: adds `element` and restores the heap order.
    ///
    /// The element starts as the last leaf and swaps with its parent while the comparator calls it
    /// strictly smaller. Stopping at an equal parent is what keeps an earlier equal element above a
    /// later one. Each comparison is `compare(element, parent)`, in that order, which matters when
    /// the comparator fails on one of the two.
    pub fn offer<E>(
        &mut self,
        element: T,
        compare: &mut impl FnMut(&T, &T) -> Result<Ordering, E>,
    ) -> Result<(), E> {
        self.items.push(element);
        let mut at = self.items.len() - 1;
        while at > 0 {
            let parent = (at - 1) / 2;
            if compare(&self.items[at], &self.items[parent])? != Ordering::Less {
                break;
            }
            self.items.swap(at, parent);
            at = parent;
        }
        Ok(())
    }

    /// `poll`: removes and returns the smallest element, or `None` when the queue is empty.
    ///
    /// The last element replaces the root and moves down. Of two children it follows the left one
    /// unless the left is strictly greater than the right, so two equal children send it left; it
    /// swaps only while it is strictly greater than that child. Comparisons are
    /// `compare(left, right)`, made only when there is a right child, then
    /// `compare(element, child)`.
    pub fn poll<E>(
        &mut self,
        compare: &mut impl FnMut(&T, &T) -> Result<Ordering, E>,
    ) -> Result<Option<T>, E> {
        let Some(last) = self.items.pop() else {
            return Ok(None);
        };
        if self.items.is_empty() {
            return Ok(Some(last));
        }
        let smallest = std::mem::replace(&mut self.items[0], last);
        let len = self.items.len();
        let mut at = 0;
        loop {
            let left = 2 * at + 1;
            if left >= len {
                break;
            }
            let right = left + 1;
            let child = if right < len
                && compare(&self.items[left], &self.items[right])? == Ordering::Greater
            {
                right
            } else {
                left
            };
            if compare(&self.items[at], &self.items[child])? != Ordering::Greater {
                break;
            }
            self.items.swap(at, child);
            at = child;
        }
        Ok(Some(smallest))
    }
}

impl<T> Default for PriorityQueue<T> {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::convert::Infallible;

    /// Compares `(key, tag)` pairs by key alone, so equal keys are ties the heap has to break.
    fn by_key(a: &(u32, char), b: &(u32, char)) -> Result<Ordering, Infallible> {
        Ok(a.0.cmp(&b.0))
    }

    fn drain(items: &[(u32, char)]) -> Vec<char> {
        let mut queue = PriorityQueue::new();
        for &item in items {
            queue.offer(item, &mut by_key).unwrap();
        }
        let mut out = Vec::new();
        while let Some((_, tag)) = queue.poll(&mut by_key).unwrap() {
            out.push(tag);
        }
        out
    }

    /// Three equal elements pushed as a, b, c. Push never moves an element past an equal parent,
    /// so the array is [a, b, c]. The first pop returns a and puts c at the root; c is not
    /// strictly greater than its child b, so it stays, and the next pop returns c before b.
    #[test]
    fn three_equal_elements_leave_first_third_second() {
        assert_eq!(drain(&[(1, 'a'), (1, 'b'), (1, 'c')]), vec!['a', 'c', 'b']);
    }

    /// x(0) then three equal elements a, b, c: the array is [x, a, b, c]. Each pop moves the last
    /// element to the root, where it meets only equal children and stays, so the equal elements
    /// come out in reverse: c, then b, then a.
    #[test]
    fn equal_elements_after_a_smaller_one_leave_in_reverse() {
        assert_eq!(
            drain(&[(0, 'x'), (1, 'a'), (1, 'b'), (1, 'c')]),
            vec!['x', 'c', 'b', 'a']
        );
    }

    /// The array is [x0, a1, b1, z2]. Popping x puts z at the root over two equal children a and
    /// b; the left one is taken because it is not strictly greater than the right, so z swaps with
    /// a and a becomes the root. Preferring the right child would put b first.
    #[test]
    fn of_two_equal_children_the_left_one_rises() {
        assert_eq!(
            drain(&[(0, 'x'), (1, 'a'), (1, 'b'), (2, 'z')]),
            vec!['x', 'a', 'b', 'z']
        );
    }

    /// The left child is strictly greater than the right, so the right one rises.
    #[test]
    fn a_strictly_greater_left_child_gives_way_to_the_right() {
        assert_eq!(
            drain(&[(0, 'x'), (2, 'a'), (1, 'b'), (5, 'z')]),
            vec!['x', 'b', 'a', 'z']
        );
    }

    #[test]
    fn a_failing_comparator_is_returned() {
        let mut queue = PriorityQueue::new();
        let mut fail = |_: &u32, _: &u32| Err::<Ordering, _>("threw");
        assert_eq!(queue.offer(1, &mut fail), Ok(()));
        assert_eq!(queue.offer(2, &mut fail), Err("threw"));
    }

    /// Popping everything yields the keys in ascending order, for many random inputs with
    /// frequent ties. The generator is a fixed xorshift, so the test is deterministic.
    #[test]
    fn draining_sorts_any_input() {
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        for _ in 0..500 {
            let len = (next() % 40) as usize;
            let keys: Vec<u32> = (0..len).map(|_| (next() % 8) as u32).collect();
            let mut queue = PriorityQueue::new();
            let mut cmp = |a: &u32, b: &u32| Ok::<_, Infallible>(a.cmp(b));
            for &key in &keys {
                queue.offer(key, &mut cmp).unwrap();
                // Interleave a pop now and then, so polls run on heaps of every shape.
                if next() % 5 == 0 {
                    let popped = queue.poll(&mut cmp).unwrap().unwrap();
                    queue.offer(popped, &mut cmp).unwrap();
                }
            }
            let mut drained = Vec::new();
            while let Some(key) = queue.poll(&mut cmp).unwrap() {
                drained.push(key);
            }
            let mut sorted = keys.clone();
            sorted.sort_unstable();
            assert_eq!(drained, sorted);
        }
    }
}
