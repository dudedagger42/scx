// Written for solidcorex. Apache-2.0.
//! A round whose net ends in a closing piece, through its record: the piece is written with the
//! net, so the body read back is the one that was built (`PF910`).

use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_record::{Limits, read_text, write_text};
use scx_surface::blend::SpanProof;
use scx_surface::{Definition, Surface};

/// How many closing pieces the rounds of `b` have.
fn closing(b: &Brep) -> usize {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(x) => Some(
                    x.base()
                        .spans()
                        .iter()
                        .filter(|s| matches!(s.proof(), SpanProof::Closing { .. }))
                        .count(),
                ),
                _ => None,
            },
            _ => None,
        })
        .sum()
}

#[test]
fn a_round_with_a_closing_piece_reads_back_as_built() {
    const KEY: &str = "report-peg-front-and-concave-rounds-together-r2";
    let calls = super::calls_of(|name| name == KEY);
    let call = calls.iter().find(|c| c.index == 5).unwrap();
    let done = super::scx_built(call, |body, _, _, cx| {
        assert!(closing(&body) > 0, "no closing piece");
        let text = write_text(&body).unwrap();
        let back = read_text(&text, &Document::default(), Limits::default()).unwrap();
        assert_eq!(closing(&back), closing(&body));
        assert_eq!(write_text(&back).unwrap(), text);
        let [was, is] = [&body, &back].map(|b| super::scx_volume(b).unwrap());
        assert_eq!(was.to_bits(), is.to_bits(), "{was} {is}");
        let found = scx_check::check(&back, cx, Scope::Import).unwrap();
        assert_eq!(found.class, Class::Solid, "{found:?}");
    });
    if let Err(l) = done {
        panic!("not built: {}", l.why());
    }
}
