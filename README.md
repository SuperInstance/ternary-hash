# ternary-hash

Hashing, fingerprinting, and similarity estimation for ternary data `{-1, 0, +1}` — polynomial rolling hash, MinHash, Bloom filters, locality-sensitive hashing, and compact sketches.

## Why This Exists

When working with ternary data, you often need to quickly compare, deduplicate, or estimate similarity between sequences. General-purpose hashing doesn't exploit the three-valued alphabet. This crate provides hash structures and algorithms designed specifically for the ternary domain, from exact hashing to probabilistic similarity estimation.

## Core Concepts

- **TernaryHash** — Polynomial rolling hash with a Mersenne prime modulus, designed for ternary alphabets
- **TernaryMinHash** — MinHash sketch for estimating Jaccard similarity between ternary sets
- **TernaryBloomFilter** — Bloom filter over single trits, answering `No` or `Maybe`
- **TernaryLSH** — Locality-sensitive hashing via banding for approximate nearest-neighbor search
- **TernarySketch** — Compact summary statistics (counts, fingerprint, mean) mergeable across streams

## Quick Start

```toml
# Cargo.toml
[dependencies]
ternary-hash = "0.1.3"
```

```rust
use ternary_hash::*;

// Exact hashing
let data: Vec<Trit> = vec![POS, ZERO, NEG, POS, ZERO];
let hash = TernaryHash::hash_slice(&data);
println!("Hash: {:016x}", hash);

// Incremental hashing
let mut h = TernaryHash::new();
h.update_slice(&data[..3]);
h.update_slice(&data[3..]);
assert_eq!(h.finish(), hash);

// MinHash similarity estimation
let mut a = TernaryMinHash::new(128);
let mut b = TernaryMinHash::new(128);
a.push_slice(&[POS, POS, ZERO, NEG]);
b.push_slice(&[POS, POS, ZERO, NEG, POS]);
println!("Estimated Jaccard: {:.3}", a.jaccard(&b));

// Bloom filter with ternary membership
let mut bf = TernaryBloomFilter::new(4096, 3);
bf.insert_slice(&[POS, ZERO]);
assert!(!bf.is_absent(POS));  // inserted -> not absent
assert!(bf.is_absent(NEG));   // never inserted -> absent (filter is sparse)
println!("Estimated FPR: {:.4}", bf.estimated_fpr());

// Locality-sensitive hashing
let lsh = TernaryLSH::new(8, 4);
let v1: Vec<Trit> = vec![1, 0, -1, 1, 0, -1, 1, 0];
let v2: Vec<Trit> = vec![1, 0, -1, 1, 0, -1, 1, 0];
let v3: Vec<Trit> = vec![-1, -1, -1, -1, -1, -1, -1, -1];
println!("v1~v2 candidates: {}", lsh.are_candidates(&v1, &v2));
println!("Matching bands: {}/{}", lsh.matching_bands(&v1, &v3), lsh.num_bands());

// Compact sketching
let mut s1 = TernarySketch::new();
let mut s2 = TernarySketch::new();
s1.add_slice(&[POS, POS, ZERO]);
s2.add_slice(&[POS, ZERO, NEG]);
println!("Similarity: {:.3}", s1.similarity(&s2));
s1.merge(&s2);
println!("Merged length: {}", s1.len());

// Fingerprinting utilities
let fp32 = fingerprint32(&data);
let fp64 = fingerprint64(&data);
println!("FNV-1a: {:08x} / {:016x}", fp32, fp64);
println!("Hamming similarity: {:.3}", hamming_similarity(&data, &data));
```

## API Overview

| Type / Function | Description |
|---|---|
| `TernaryHash` | Rolling polynomial hash (streaming or one-shot) |
| `TernaryMinHash` | Jaccard similarity estimation via MinHash sketches |
| `TernaryBloomFilter` | Probabilistic membership: `No` or `Maybe` |
| `TernaryMembership` | `Yes` / `No` / `Maybe` enum |
| `TernaryLSH` | Band-based locality-sensitive hashing |
| `TernarySketch` | Mergeable compact summary with fingerprint |
| `fingerprint32` / `fingerprint64` | FNV-1a fingerprints |
| `hamming_similarity` | Position-match ratio between two sequences |

## How It Works

**TernaryHash** is the polynomial hash `h = h*31 + d (mod 2^61 - 1)`,
where the digit `d` is `trit + 2`, i.e. trits `{-1, 0, +1}` map to
digits `{1, 2, 3}`. Digits start at 1, not 0, so leading `Neutral`s
change the hash: `[0]` and `[0, 0]` differ, as they should for a
sequence hash. The modulus is the Mersenne prime `2^61 - 1`; the
update widens to `u128` before reducing, so long inputs cannot
overflow. This is a fingerprint for equality checks and bucketing,
not a cryptographic hash — collisions are findable and there is no
key. `with_params(base, modulus)` requires `modulus > 1`; a zero
modulus panics on the first update.

**Theory of the estimators.** MinHash (Broder 1997) estimates Jaccard
similarity `J = |A ∩ B| / |A ∪ B|` by the fraction of `k` hash
functions whose minima agree; the estimate is unbiased with standard
error about `sqrt(J(1-J)/k)`. A Bloom filter (Bloom 1970) with `m`
bits, `k` hashes and `n` inserted elements has false-positive rate
about `(1 - e^(-kn/m))^k` — here `n <= 3`, since only three trits
exist (see Limitations). Banded LSH (Indyk & Motwani 1998) makes two
vectors candidates when any of `b` bands of `r` rows matches, an
S-curve in similarity with threshold near `(1/b)^(1/r)` for the
classic MinHash banding this is modelled on; this crate's bands are
exact trit slices, so read that as the design analogy, not a proven
bound for this code.

**TernaryMinHash** maintains `k` independent hash functions and tracks the minimum value seen for each. Jaccard similarity is estimated by the fraction of matching minimum values between two sketches.

**TernaryBloomFilter** uses `k` hash positions per element. A query returns `No` (definitely absent) or `Maybe` (present, or a false positive). It never returns `Yes`; the variant stays in the enum for other uses.

**TernaryLSH** divides a trit vector's hash into bands. Two vectors are similarity candidates if any band matches — tunable sensitivity via band count and rows per band. A band counts only if both vectors have trits in it and they are equal. `hash()` still returns a value for a band past the end of a vector, so compare with `are_candidates`, not with raw hashes.

**TernarySketch** maintains per-value counts `[neg, zero, pos]`, a rolling fingerprint, length, and weighted sum. Sketches can be merged for distributed aggregation.

## Use Cases

1. **Duplicate detection in ternary datasets** — Hash sequences to quickly identify identical or near-identical entries
2. **Approximate nearest-neighbor search** — Use LSH to prune candidates before expensive exact comparisons
3. **Streaming aggregation** — Merge sketches from distributed ternary data sources without storing raw data
4. **Real-time deduplication** — Bloom filters for ternary event streams where exact membership isn't required

## Worked example (measured)

`cargo run --example worked_example` prints:

```text
hash=00000000a22bdf43 fp32=8fbe6c6b fp64=6e387e071d90be8b
minhash estimate=0.623 exact=0.667
bloom pos_absent=false neg_absent=true est_fpr=0.000000
sketch similarity=0.775 counts1=[0, 1, 2]
hamming_similarity(data,data)=1.000
```

The MinHash line is the honest one: with `k = 512` hashes the
estimate is 0.623 against an exact set Jaccard of 2/3 ≈ 0.667 — an
error of 0.044, consistent with the `sqrt(J(1-J)/k) ≈ 0.021`
standard error being a typical, not worst, deviation. Budget `k`
from the error you can tolerate, and remember the sets here are sets
of trit *values* (at most three elements), not positions.

## Known Limitations

- **The Bloom filter holds single trits**: there are only three possible elements, so three flags would answer exactly. The filter is here for the interface, not to save space.

- **MinHash operates on individual trits**: `TernaryMinHash::push()` hashes one trit at a time, so it compares which of the three values each side has seen. Repeats and order change nothing. It is not a similarity of two vectors position by position. With 512 hashes the worst error against the exact set Jaccard was 0.045, over all pairs of non-empty vectors up to length 3.

- **LSH needs vectors of one length**: a band cut short by the end of a vector matches only an equally short, equal band.

- **Merged fingerprints are not stream fingerprints**: `a.merge(&b)` gives a different fingerprint from sketching the two sequences end to end. Counts, length and sum do add up.

- **Input is not checked everywhere**: `Trit` is a plain `i8`. `TernarySketch::add` panics on a value outside -1..=1; the other types hash it like any other number.

- **TernarySketch similarity is count-based, not order-aware**: `TernarySketch::similarity()` computes cosine similarity over per-value counts `[neg, zero, pos]`, discarding sequence order entirely. `[1, 0, -1]` and `[-1, 0, 1]` produce identical sketches (same counts), so similarity is 1.0 despite being opposite sequences.

- **Rolling hash has no removal operation**: `TernaryHash` supports incremental `update()` but cannot remove old elements, so it cannot maintain a sliding-window hash without recomputing from scratch.

## Related crates

- [`ternary-types`](https://crates.io/crates/ternary-types) — the
  shared `Ternary` enum (this crate uses a plain `i8` alias instead).
- [`ternary-bloom-filter`](https://crates.io/crates/ternary-bloom-filter) —
  a standalone ternary Bloom filter.
- [`ternary-compression`](https://crates.io/crates/ternary-compression),
  [`ternary-steganography`](https://crates.io/crates/ternary-steganography) —
  sequence coding over the same alphabet.

## References

1. Broder, A. Z. (1997). "On the Resemblance and Containment of
   Documents." *SEQUENCES '97*, 21–29. — MinHash.
2. Bloom, B. H. (1970). "Space/Time Trade-offs in Hash Coding with
   Allowable Errors." *Communications of the ACM* 13(7), 422–426.
3. Indyk, P., Motwani, R. (1998). "Approximate Nearest Neighbors:
   Towards Removing the Curse of Dimensionality." *STOC '98*, 604–613.
4. Fowler, G., Noll, L. C., Vo, K.-P. FNV hash specification,
   <http://www.isthe.com/chongo/tech/comp/fnv/>.

## License

MIT
