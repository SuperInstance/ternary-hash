// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use ternary_hash::{TernaryHash, NEG, POS, ZERO};
    let data = [POS, ZERO, NEG, POS, ZERO];
    let mut h = TernaryHash::new();
    h.update_slice(&data[..3]); h.update_slice(&data[3..]);
    assert_eq!(h.finish(), TernaryHash::hash_slice(&data));
}
