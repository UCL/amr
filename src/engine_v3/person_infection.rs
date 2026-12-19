pub(crate) const NO_PERSON_INFECTION_LINK: u32 = u32::MAX;
const NO_LINK: u32 = NO_PERSON_INFECTION_LINK;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PersonInfectionRef {
    pub link: u32,
    pub person: u32,
    pub bacteria: u8,
    pub record: u32,
}

/// Sparse cross-index between person-owned decisions and bacteria-owned slabs.
///
/// Every live infection has exactly one stable link. Bacteria slabs may
/// swap-remove records; only the moved link's `record` field then changes.
/// Person-oriented phases walk only that person's live infections instead of
/// probing every bacterium or maintaining a dense person-by-bacterium matrix.
pub(crate) struct PersonInfectionIndex {
    head_by_person: Vec<u32>,
    person: Vec<u32>,
    bacteria: Vec<u8>,
    record: Vec<u32>,
    next: Vec<u32>,
    previous: Vec<u32>,
    occupied: Vec<u8>,
    free: Vec<u32>,
    len: usize,
}

impl PersonInfectionIndex {
    pub(crate) fn new(people: usize) -> Self {
        Self {
            head_by_person: vec![NO_LINK; people],
            person: Vec::new(),
            bacteria: Vec::new(),
            record: Vec::new(),
            next: Vec::new(),
            previous: Vec::new(),
            occupied: Vec::new(),
            free: Vec::new(),
            len: 0,
        }
    }

    #[inline]
    pub(crate) fn len(&self) -> usize {
        self.len
    }

    pub(crate) fn assert_pristine(&self, people: usize) {
        assert_eq!(self.head_by_person.len(), people);
        assert!(self.head_by_person.iter().all(|&head| head == NO_LINK));
        assert!(self.person.is_empty());
        assert!(self.bacteria.is_empty());
        assert!(self.record.is_empty());
        assert!(self.next.is_empty());
        assert!(self.previous.is_empty());
        assert!(self.occupied.is_empty());
        assert!(self.free.is_empty());
        assert_eq!(self.len, 0);
    }

    pub(crate) fn insert(&mut self, person: usize, bacteria: usize, record: usize) -> u32 {
        assert!(person < self.head_by_person.len());
        assert!(bacteria <= u8::MAX as usize);
        assert!(record <= u32::MAX as usize);
        let link = if let Some(link) = self.free.pop() {
            link
        } else {
            let link: u32 = self
                .person
                .len()
                .try_into()
                .expect("v3 person-infection link overflow");
            self.person.push(0);
            self.bacteria.push(0);
            self.record.push(0);
            self.next.push(NO_LINK);
            self.previous.push(NO_LINK);
            self.occupied.push(0);
            link
        };
        let idx = link as usize;
        debug_assert_eq!(self.occupied[idx], 0);
        let old_head = self.head_by_person[person];
        self.person[idx] = person as u32;
        self.bacteria[idx] = bacteria as u8;
        self.record[idx] = record as u32;
        self.next[idx] = old_head;
        self.previous[idx] = NO_LINK;
        self.occupied[idx] = 1;
        if old_head != NO_LINK {
            self.previous[old_head as usize] = link;
        }
        self.head_by_person[person] = link;
        self.len += 1;
        link
    }

    pub(crate) fn remove(&mut self, link: u32) -> PersonInfectionRef {
        let idx = link as usize;
        assert_eq!(self.occupied[idx], 1, "removing inactive infection link");
        let value = self.get(link);
        let previous = self.previous[idx];
        let next = self.next[idx];
        if previous == NO_LINK {
            self.head_by_person[value.person as usize] = next;
        } else {
            self.next[previous as usize] = next;
        }
        if next != NO_LINK {
            self.previous[next as usize] = previous;
        }
        self.next[idx] = NO_LINK;
        self.previous[idx] = NO_LINK;
        self.occupied[idx] = 0;
        self.free.push(link);
        self.len -= 1;
        value
    }

    #[inline]
    pub(crate) fn update_record(&mut self, link: u32, record: usize) {
        debug_assert_eq!(self.occupied[link as usize], 1);
        self.record[link as usize] = record
            .try_into()
            .expect("v3 bacteria-owned infection record overflow");
    }

    #[inline]
    pub(crate) fn get(&self, link: u32) -> PersonInfectionRef {
        let idx = link as usize;
        debug_assert_eq!(self.occupied[idx], 1);
        PersonInfectionRef {
            link,
            person: self.person[idx],
            bacteria: self.bacteria[idx],
            record: self.record[idx],
        }
    }

    #[inline]
    pub(crate) fn records_for_person(&self, person: usize) -> PersonInfectionRecords<'_> {
        PersonInfectionRecords {
            index: self,
            next: self.head_by_person[person],
        }
    }

    pub(crate) fn first_for_person(&self, person: usize) -> Option<PersonInfectionRef> {
        let link = self.head_by_person[person];
        (link != NO_LINK).then(|| self.get(link))
    }

    #[inline]
    pub(crate) fn find_bacteria(
        &self,
        person: usize,
        bacteria: usize,
    ) -> Option<PersonInfectionRef> {
        debug_assert!(bacteria <= u8::MAX as usize);
        self.records_for_person(person)
            .find(|reference| reference.bacteria as usize == bacteria)
    }

    #[cfg(any(test, debug_assertions))]
    pub(crate) fn assert_invariants(&self) {
        let mut seen = vec![0u8; self.person.len()];
        let mut count = 0usize;
        for person in 0..self.head_by_person.len() {
            let mut previous = NO_LINK;
            let mut link = self.head_by_person[person];
            while link != NO_LINK {
                let idx = link as usize;
                assert_eq!(self.occupied[idx], 1);
                assert_eq!(self.person[idx] as usize, person);
                assert_eq!(self.previous[idx], previous);
                assert_eq!(seen[idx], 0);
                seen[idx] = 1;
                count += 1;
                previous = link;
                link = self.next[idx];
            }
        }
        assert_eq!(count, self.len);
        for (link, &occupied) in self.occupied.iter().enumerate() {
            assert_eq!(seen[link], occupied);
        }
        for &link in &self.free {
            assert_eq!(self.occupied[link as usize], 0);
        }
    }
}

pub(crate) struct PersonInfectionRecords<'a> {
    index: &'a PersonInfectionIndex,
    next: u32,
}

impl Iterator for PersonInfectionRecords<'_> {
    type Item = PersonInfectionRef;

    fn next(&mut self) -> Option<Self::Item> {
        if self.next == NO_LINK {
            return None;
        }
        let link = self.next;
        self.next = self.index.next[link as usize];
        Some(self.index.get(link))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_person_infection_index_tracks_swap_remove_and_reuse() {
        let mut index = PersonInfectionIndex::new(8);
        let a = index.insert(3, 2, 0);
        let b = index.insert(3, 7, 4);
        let c = index.insert(5, 7, 1);
        assert_eq!(index.records_for_person(3).count(), 2);
        assert_eq!(index.records_for_person(5).count(), 1);
        assert_eq!(index.find_bacteria(3, 7).unwrap().record, 4);
        assert!(index.find_bacteria(3, 6).is_none());
        index.update_record(c, 0);
        assert_eq!(index.get(c).record, 0);
        assert_eq!(index.remove(a).bacteria, 2);
        assert_eq!(index.records_for_person(3).next().unwrap().link, b);
        let reused = index.insert(6, 1, 9);
        assert_eq!(reused, a);
        assert_eq!(index.len(), 3);
        index.assert_invariants();
    }
}
