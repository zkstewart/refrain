//! Domains and class of every sequence of a FASTA: domains LIBRARY
use refrain::{protein::*, seq::*};
fn main() {
    let db = Db::bundled();
    for (n, s) in read_fasta(&std::env::args().nth(1).unwrap()).unwrap() {
        let d = db.search(&s, 1e-3, 1e6);
        println!("{n}\n  class {:?}", classify(&d, s.len()));
        for x in best(&d) { println!("  {} {} {} {}-{} {} bits {:.0} E {:.1e} cover {:.2}", x.name, x.class, x.role, x.s, x.e, if x.rev { '-' } else { '+' }, x.bits, x.evalue, x.cover); }
    }
}
