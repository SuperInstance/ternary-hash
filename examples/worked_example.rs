use ternary_hash::*;

fn main() {
    let data: Vec<Trit> = vec![POS, ZERO, NEG, POS, ZERO, NEG, POS];
    println!(
        "hash={:016x} fp32={:08x} fp64={:016x}",
        TernaryHash::hash_slice(&data),
        fingerprint32(&data),
        fingerprint64(&data)
    );

    // MinHash here compares the SET of trit values seen, not positions.
    // A sees {-1,0,+1}, B sees {0,+1}: exact Jaccard = 2/3 = 0.667.
    let (mut a, mut b) = (TernaryMinHash::new(512), TernaryMinHash::new(512));
    a.push_slice(&[POS, ZERO, NEG]);
    b.push_slice(&[POS, ZERO]);
    println!("minhash estimate={:.3} exact=0.667", a.jaccard(&b));

    let mut bf = TernaryBloomFilter::new(4096, 3);
    bf.insert_slice(&[POS, ZERO]);
    println!(
        "bloom pos_absent={} neg_absent={} est_fpr={:.6}",
        bf.is_absent(POS),
        bf.is_absent(NEG),
        bf.estimated_fpr()
    );

    let (mut s1, mut s2) = (TernarySketch::new(), TernarySketch::new());
    s1.add_slice(&[POS, POS, ZERO]);
    s2.add_slice(&[POS, ZERO, NEG]);
    println!(
        "sketch similarity={:.3} counts1={:?}",
        s1.similarity(&s2),
        s1.counts()
    );
    println!(
        "hamming_similarity(data,data)={:.3}",
        hamming_similarity(&data, &data)
    );
}
