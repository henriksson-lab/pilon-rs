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
    GenomeRegion::new(Region::new("contig", 1, reference.len() as i32), reference).unwrap()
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
fn max_break_keeps_first_tie() {
    let config = config();
    let mut region = region(&[b'A'; 280]);
    region.frag_coverage[104] = 10;
    region.frag_coverage[106] = 20;
    region.frag_coverage[107] = 20;
    region.initialize_pileups(&config);
    region.pileup_region.as_mut().unwrap().read_count = 1;
    region.post_process(&[], &config).unwrap();
    assert_eq!(region.max_break(&Region::new("contig", 4, 8)), 7);
}

#[test]
fn smoothing_starts_with_the_first_full_window() {
    let smooth = GenomeRegion::smooth(&[9, 0, 0, 0, 0, 4], 4);
    assert_eq!(smooth, [2, 2, 0, 1, 1, 1]);
    assert_eq!(GenomeRegion::smooth(&[1, 2, 4, 5], 4), [3; 4]);
}

#[test]
fn motifs_continue_past_the_region() {
    let mut region = GenomeRegion::new(Region::new("contig", 3, 5), b"CCAGGGGT").unwrap();
    region.exclude_motifs(true);
    assert_eq!(region.excluded, [true, true, false]);
}

#[test]
fn several_fixes_are_applied_together() {
    let mut region = region(b"ACGTACGT");
    let fixes = [
        (9, Vec::new(), b"GG".to_vec()),
        (5, b"AC".to_vec(), Vec::new()),
        (2, b"C".to_vec(), b"T".to_vec()),
    ];
    region.fix_issues(&fixes, &config());
    assert_eq!(region.bases, b"ATGTGTGG");
}
