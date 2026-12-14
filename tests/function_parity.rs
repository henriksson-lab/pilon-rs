use std::sync::Arc;

use pilon::{
    assembler::{Assembler, MIN_DEPTH},
    gap_filler::GapFiller,
    genome_region::GenomeRegion,
    pilon::{Config, Options},
    region::Region,
};

fn config() -> Config {
    Config::new(
        Options {
            k: 1,
            ..Options::default()
        },
        Vec::new(),
    )
    .unwrap()
}

fn region(reference: &[u8]) -> GenomeRegion {
    GenomeRegion::new(
        Region::new("contig", 1, reference.len() as i32),
        Arc::from(reference),
    )
}

#[test]
fn equally_scored_break_joins_prefer_the_first_unique_candidate() {
    // Exercised directly against GapFiller.breakJoins in the v1.24 JAR.
    let config = config();
    let region = region(b"TTCGGGTTT");
    let filler = GapFiller::new(&region, &[], &[], &config);
    let forward = [b"TGCGGG".to_vec(), b"TACGGG".to_vec(), b"TGCGGG".to_vec()];
    let reverse = [b"GGGTTT".to_vec()];

    assert_eq!(
        filler.break_joins(1, &forward, &reverse, 9),
        vec![(2, b"TCGGG".to_vec(), b"GCGGGT".to_vec())]
    );
    assert_eq!(
        filler.break_joins(1, &forward[1..], &reverse, 9),
        vec![(2, b"TCGGG".to_vec(), b"ACGGGT".to_vec())]
    );
}

#[test]
fn tandem_repeat_setting_controls_graph_walk() {
    let mut config = config();
    let mut assembler = Assembler::new(MIN_DEPTH, &config);
    assembler.graph_seq(b"ACA");
    assert_eq!(assembler.paths_forward(b"A"), vec![b"AC".to_vec()]);
    assert_eq!(assembler.loop_sequence, b"AC");

    config.tr_safe = false;
    let mut assembler = Assembler::new(MIN_DEPTH, &config);
    assembler.graph_seq(b"ACA");
    assert_eq!(assembler.paths_forward(b"A"), vec![b"ACAC".to_vec()]);
    assert_eq!(assembler.loop_sequence, b"AC");
}

#[test]
fn region_motifs_fold_case_through_base_at() {
    let mut region = region(b"ccaggggt");
    region.exclude_motifs(true);
    assert_eq!(
        region.excluded,
        [false, false, true, true, false, false, false, false]
    );
    assert_eq!(region.homo_run(4), 4);
}

#[test]
fn max_break_uses_upstreams_coverage_indices_and_keeps_first_tie() {
    let config = config();
    let mut region = region(&[b'A'; 280]);
    region.frag_coverage[104] = 10;
    region.frag_coverage[106] = 20;
    region.frag_coverage[107] = 20;
    region.initialize_pileups(&config);
    region.pileup_region.as_mut().unwrap().read_count = 1;
    region.post_process(&[], &config);
    assert_eq!(region.max_break(&Region::new("contig", 4, 8)), 6);
}
