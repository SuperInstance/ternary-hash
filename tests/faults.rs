use std::collections::BTreeSet;
use ternary_hash::*;

fn all_vectors(max_len: u32) -> Vec<Vec<Trit>> {
    let mut out = Vec::new();
    for len in 0..=max_len {
        for mut n in 0..3u32.pow(len) {
            let mut v = Vec::new();
            for _ in 0..len {
                v.push((n % 3) as i8 - 1);
                n /= 3;
            }
            out.push(v);
        }
    }
    out
}

#[test]
fn lsh_matches_only_bands_that_hold_equal_trits() {
    assert!(!TernaryLSH::new(4, 8).are_candidates(&[1, 1], &[-1, -1, -1]));
    let vs = all_vectors(5);
    for (bands, rows) in [(1, 1), (4, 2), (3, 2), (4, 8), (2, 0), (0, 3)] {
        let lsh = TernaryLSH::new(bands, rows);
        for a in &vs {
            for b in &vs {
                let want = (0..bands)
                    .filter(|i| {
                        let x: Vec<_> = a.iter().skip(i * rows).take(rows).collect();
                        let y: Vec<_> = b.iter().skip(i * rows).take(rows).collect();
                        !x.is_empty() && x == y
                    })
                    .count();
                assert_eq!(lsh.matching_bands(a, b), want, "{bands}x{rows} {a:?} {b:?}");
                assert_eq!(lsh.are_candidates(a, b), want > 0);
            }
        }
    }
}

#[test]
fn bloom_never_claims_certain_membership() {
    // One bit: every trit collides, so -1 is a false positive here.
    let mut bf = TernaryBloomFilter::new(1, 1);
    bf.insert(1);
    assert_eq!(bf.contains(-1), TernaryMembership::Maybe);
    assert_eq!(bf.contains(1), TernaryMembership::Maybe);
}

#[test]
fn bloom_with_zero_bits_does_not_panic() {
    let mut bf = TernaryBloomFilter::new(0, 3);
    assert_eq!(bf.contains(1), TernaryMembership::No);
    bf.insert(1);
    assert_eq!(bf.contains(1), TernaryMembership::Maybe);
}

#[test]
#[should_panic(expected = "not a trit")]
fn sketch_rejects_a_non_trit_by_name() {
    TernarySketch::new().add(2);
}

#[test]
fn hashing_any_i8_does_not_overflow() {
    let odd: Vec<Trit> = vec![i8::MIN, -2, 2, i8::MAX];
    TernaryHash::hash_slice(&odd);
    fingerprint32(&odd);
    fingerprint64(&odd);
    TernaryMinHash::new(4).push_slice(&odd);
    TernaryBloomFilter::new(64, 2).insert_slice(&odd);
    TernaryLSH::new(1, 4).hash(&odd);
}

#[test]
fn minhash_with_no_hashes_is_not_nan() {
    assert_eq!(TernaryMinHash::new(0).jaccard(&TernaryMinHash::new(0)), 0.0);
}

/// Independent check of the rolling hash against exact arithmetic.
#[test]
fn hash_matches_the_formula() {
    let p: u128 = (1 << 61) - 1;
    for v in all_vectors(8) {
        let want = v.iter().fold(0u128, |h, &t| (h * 31 + (t + 2) as u128) % p);
        assert_eq!(TernaryHash::hash_slice(&v) as u128, want);
    }
}

/// MinHash sees the set of values, not how often each occurs.
#[test]
fn minhash_ignores_repeats_and_tracks_set_jaccard() {
    let vs = all_vectors(3);
    let mut worst = 0.0f64;
    for a in &vs {
        for b in &vs {
            let sa: BTreeSet<_> = a.iter().collect();
            let sb: BTreeSet<_> = b.iter().collect();
            if sa.is_empty() || sb.is_empty() {
                continue;
            }
            let want = sa.intersection(&sb).count() as f64 / sa.union(&sb).count() as f64;
            let (mut x, mut y) = (TernaryMinHash::new(512), TernaryMinHash::new(512));
            x.push_slice(a);
            y.push_slice(b);
            y.push_slice(b);
            worst = worst.max((x.jaccard(&y) - want).abs());
        }
    }
    println!("worst MinHash error with 512 hashes: {worst}");
    assert!(worst < 0.1, "{worst}");
}
