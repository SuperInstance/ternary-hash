# Changelog

## 0.1.3

- Documentation corrected against the code (hash digits are
  `trit + 2` in {1,2,3}, not {0,1,2}), estimator theory with error
  terms, measured worked example (`examples/worked_example.rs`),
  references, cross-links only to published crates, crate metadata.
  No API or behaviour changes.

## 0.1.2

- `TernaryHash` no longer overflows on long input. 0.1.1 as published does.
- `TernaryLSH`: a band past the end of both vectors no longer counts as a match. `[1, 1]` and `[-1, -1, -1]` are no longer candidates. Two empty vectors are not candidates.
- `TernaryBloomFilter::contains` never answers `Yes`; it answered `Yes` for small filters, although it can be a false positive.
- `TernaryBloomFilter::new(0, _)` uses one bit instead of panicking on use.
- `TernarySketch::add` panics with "is not a trit" instead of an index error.
- Values of `i8` outside -1..=1 no longer overflow in the hash functions.
- `TernaryMinHash::jaccard` with no hashes returns 0.0, not NaN.
