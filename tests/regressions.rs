//! Bugs found by audits, in the port and in Pilon 1.24. See UPSTREAM_BUGS.md.

use std::{
    fmt::Write as _,
    fs::{self, File},
    io::{Cursor, Write as _},
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

use noodles::{
    bam, csi,
    sam::{self, alignment::io::Write as _},
};
use pilon::{
    bam_file::{BamFile, BamType, ReadType},
    bases,
    genome_file::GenomeFile,
    pilon::{run, Config, Options},
    tracks::Tracks,
};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> Self {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let count = COUNT.fetch_add(1, Ordering::Relaxed);
        let path =
            std::env::temp_dir().join(format!("pilon-regression-{}-{count}", std::process::id()));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// A sequence without repeats longer than a few bases.
fn random_bases(length: usize) -> String {
    let mut state = 12_345u32;
    (0..length)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            char::from(b"ACGT"[(state >> 16) as usize % 4])
        })
        .collect()
}

fn write_bam(path: &Path, contigs: &[(&str, usize)], records: &str) {
    let mut text = "@HD\tVN:1.6\tSO:coordinate\n".to_owned();
    for (name, length) in contigs {
        writeln!(text, "@SQ\tSN:{name}\tLN:{length}").unwrap();
    }
    text.push_str(records);
    let mut reader = sam::io::Reader::new(Cursor::new(text));
    let header = reader.read_header().unwrap();
    let mut writer = bam::io::Writer::new(File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.records() {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
    let index = bam::fs::index(path).unwrap();
    bam::bai::fs::write(path.with_extension("bai"), &index).unwrap();
}

fn options(fix: &str) -> Options {
    Options {
        fix: vec![fix.into()],
        changes: true,
        ..Options::default()
    }
}

fn polish(
    reference: &str,
    records: &str,
    kind: BamType,
    options: Options,
) -> std::io::Result<Scratch> {
    polish_as(ReadType::Short, reference, records, kind, options)
}

/// Run the file-based API. Returns the directory with its outputs.
fn polish_as(
    read_type: ReadType,
    reference: &str,
    records: &str,
    kind: BamType,
    options: Options,
) -> std::io::Result<Scratch> {
    let dir = Scratch::new();
    let genome = dir.0.join("ref.fa");
    fs::write(&genome, format!(">ctg\n{reference}\n")).unwrap();
    let alignments = dir.0.join("reads.bam");
    write_bam(&alignments, &[("ctg", reference.len())], records);
    let options = Options {
        genome: Some(genome),
        outdir: Some(dir.0.clone()),
        ..options
    };
    let config = Config::new(options, Vec::new()).unwrap();
    run(&config, [(alignments, kind, read_type)])?;
    Ok(dir)
}

fn output(dir: &Scratch, name: &str) -> String {
    fs::read_to_string(dir.0.join(name)).unwrap()
}

fn polished(dir: &Scratch) -> String {
    output(dir, "pilon.fasta").lines().skip(1).collect()
}

/// Reads of 100 bases with a deletion after 50 of them, at the given position.
fn deletion_reads(reference: &str, position: usize, length: usize) -> String {
    let start = position - 50;
    let bases = format!(
        "{}{}",
        &reference[start - 1..position - 1],
        &reference[position - 1 + length..position + 49 + length]
    );
    (0..12).fold(String::new(), |mut text, i| {
        writeln!(
            text,
            "r{i}\t0\tctg\t{start}\t60\t50M{length}D50M\t*\t0\t0\t{bases}\t{}",
            "I".repeat(100)
        )
        .unwrap();
        text
    })
}

fn reference_with(at: usize, insert: &str) -> String {
    let bases = random_bases(600);
    format!("{}{insert}{}", &bases[..at], &bases[at..])
}

#[test]
fn deletions_need_not_be_left_aligned() {
    let reference = reference_with(300, "CGAAAAAAGC");
    // The reads lack the last A of the run at 303-308.
    let records = deletion_reads(&reference, 308, 1);
    let dir = polish(&reference, &records, BamType::Unpaired, options("bases")).unwrap();
    assert_eq!(
        output(&dir, "pilon.changes").trim(),
        "ctg:303 ctg_pilon:303 A ."
    );
    assert_eq!(polished(&dir).len(), reference.len() - 1);
}

#[test]
fn deletions_can_cross_chunk_boundaries() {
    let reference = random_bases(600);
    let records = deletion_reads(&reference, 299, 5);
    let expected = format!("{}{}", &reference[..298], &reference[303..]);
    for chunksize in [600, 300] {
        let options = Options {
            chunksize,
            ..options("bases")
        };
        let dir = polish(&reference, &records, BamType::Unpaired, options).unwrap();
        assert_eq!(polished(&dir), expected, "chunksize {chunksize}");
    }
}

#[test]
fn lowercase_references_give_the_same_calls() {
    let reference = reference_with(300, "CGAAAAAAGC");
    let records = deletion_reads(&reference, 308, 1);
    let soft_masked = reference.to_lowercase();
    let dir = polish(&soft_masked, &records, BamType::Unpaired, options("bases")).unwrap();
    assert_eq!(
        output(&dir, "pilon.changes").trim(),
        "ctg:303 ctg_pilon:303 A ."
    );
}

#[test]
fn vcf_reports_indels_at_the_first_base_of_a_chunk() {
    let mut reference = random_bases(600);
    reference.replace_range(299..303, "CGTC");
    let records = deletion_reads(&reference, 301, 1);
    let options = Options {
        chunksize: 300,
        vcf: true,
        ..options("bases")
    };
    let dir = polish(&reference, &records, BamType::Unpaired, options).unwrap();
    assert!(output(&dir, "pilon.vcf").contains("ctg\t300\t.\tCG\tC\t.\tPASS"));
}

#[test]
fn clipped_reads_without_a_sequence_are_accepted() {
    let reference = random_bases(600);
    let records = "r\t0\tctg\t101\t60\t20S80M\t*\t0\t0\t*\t*\n";
    let dir = polish(&reference, records, BamType::Unpaired, options("bases")).unwrap();
    assert_eq!(polished(&dir), reference);
}

#[test]
fn novel_assembly_ignores_unmapped_reads_placed_with_their_mates() {
    let reference = random_bases(600);
    let novel: String = random_bases(2000)[1000..].to_owned();
    let placed = |place: &str| {
        (0..870).fold(String::new(), |mut text, start| {
            let bases = &novel[start..start + 120];
            for copy in 0..6 {
                writeln!(
                    text,
                    "u{start}_{copy}\t4\t{place}\t0\t*\t*\t0\t0\t{bases}\t*"
                )
                .unwrap();
            }
            text
        })
    };
    for (place, contigs) in [("ctg\t500", 1), ("*\t0", 2)] {
        let records = placed(place);
        let dir = polish(
            &reference,
            &records,
            BamType::Unpaired,
            options("all,novel"),
        )
        .unwrap();
        assert_eq!(output(&dir, "pilon.fasta").matches('>').count(), contigs);
    }
}

#[test]
fn absolute_output_names_stay_inside_the_output_directory() {
    let config = Config::new(
        Options {
            outdir: Some("out".into()),
            output: "/name".into(),
            ..Options::default()
        },
        Vec::new(),
    )
    .unwrap();
    assert_eq!(config.output_file(".vcf"), PathBuf::from("out//name.vcf"));
}

fn load(fasta: &[u8]) -> std::io::Result<Vec<(String, Vec<u8>)>> {
    let config = Config::new(Options::default(), Vec::new())?;
    let genome = GenomeFile::from_fasta(fasta, &config)?;
    Ok((genome.contigs.into_iter())
        .map(|(name, bases)| (name, bases.to_vec()))
        .collect())
}

#[test]
fn fasta_is_read_like_htsjdk() {
    let expected = vec![
        ("a".to_string(), b"ACGTac".to_vec()),
        ("b".to_string(), b"GG".to_vec()),
    ];
    let text = b"\n> a caf\xe9\r\nACGT  \r\n\nac\t\n>b\nGG";
    assert_eq!(load(text).unwrap(), expected);

    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gzip.write_all(text).unwrap();
    assert_eq!(load(&gzip.finish().unwrap()).unwrap(), expected);

    for invalid in [&b""[..], b"ACGT\n", b">\nACGT\n", b">a\xff\nACGT\n"] {
        assert!(load(invalid).is_err());
    }
}

#[test]
fn a_reference_is_polished_only_once() {
    let reference = random_bases(600);
    let dir = Scratch::new();
    let path = dir.0.join("reads.bam");
    write_bam(&path, &[("ctg", 600)], &deletion_reads(&reference, 300, 2));
    let config = Config::new(options("bases"), Vec::new()).unwrap();
    let fasta = format!(">ctg\n{reference}\n");
    let mut genome = GenomeFile::from_fasta(fasta.as_bytes(), &config).unwrap();
    let mut bams = [BamFile::new(path, BamType::Unpaired, ReadType::Short).unwrap()];
    let mut polish = || genome.polish_into(&mut bams, &config, &mut Vec::new(), &mut Vec::new());
    assert!(polish().is_ok());
    assert!(polish().is_err());
}

#[test]
fn a_bad_vcf_path_leaves_the_reference_usable() {
    let dir = Scratch::new();
    let reference = random_bases(400);
    let path = dir.0.join("r.bam");
    write_bam(&path, &[("ctg", 400)], &deletion_reads(&reference, 200, 2));
    let fasta = format!(">ctg\n{reference}\n");
    let config = |outdir| {
        let options = Options {
            outdir: Some(outdir),
            vcf: true,
            ..options("bases")
        };
        Config::new(options, Vec::new()).unwrap()
    };
    let bad = config(dir.0.join("missing"));
    let mut genome = GenomeFile::from_fasta(fasta.as_bytes(), &bad).unwrap();
    let mut bams = [BamFile::new(path, BamType::Unpaired, ReadType::Short).unwrap()];
    assert!(genome.process_regions(&mut bams, &bad).is_err());
    genome
        .process_regions(&mut bams, &config(dir.0.clone()))
        .unwrap();
}

#[test]
fn an_input_error_leaves_the_reference_usable() {
    let dir = Scratch::new();
    let config = Config::new(options("bases"), Vec::new()).unwrap();
    let fasta = format!(">ctg\n{}\n", random_bases(600));
    let mut genome = GenomeFile::from_fasta(fasta.as_bytes(), &config).unwrap();
    let mut polish = |name: &str| {
        let path = dir.0.join(name).with_extension("bam");
        write_bam(&path, &[(name, 600)], "");
        let mut bams = [BamFile::new(path, BamType::Unpaired, ReadType::Short).unwrap()];
        genome.polish_into(&mut bams, &config, &mut Vec::new(), &mut Vec::new())
    };
    assert!(polish("other").is_err());
    assert!(polish("ctg").is_ok());
}

#[test]
fn long_read_rules_follow_the_type_of_the_input() {
    let reference = reference_with(300, "CGAAAAAAGC");
    // The reads have a G at the first A of the run.
    let mut bases = reference[252..352].to_owned();
    bases.replace_range(50..51, "G");
    let quality = "I".repeat(100);
    let records: String = (0..12)
        .map(|i| format!("r{i}\t0\tctg\t253\t60\t100M\t*\t0\t0\t{bases}\t{quality}\n"))
        .collect();
    for (kind, count) in [(ReadType::Short, 1), (ReadType::Pacbio, 0)] {
        let options = options("bases");
        let dir = polish_as(kind, &reference, &records, BamType::Unpaired, options).unwrap();
        assert_eq!(output(&dir, "pilon.changes").lines().count(), count);
    }
}

#[test]
fn long_reads_do_not_outvote_an_insertion_that_they_cannot_show() {
    let reference = reference_with(300, "CAAAAAAG");
    let bases = format!("{}A{}", &reference[251..301], &reference[301..351]);
    let quality = "I".repeat(101);
    let records: String = (0..12)
        .map(|i| format!("r{i}\t0\tctg\t252\t60\t50M1I50M\t*\t0\t0\t{bases}\t{quality}\n"))
        .collect();
    let dir = Scratch::new();
    let genome = dir.0.join("ref.fa");
    fs::write(&genome, format!(">ctg\n{reference}\n")).unwrap();
    let alignments = dir.0.join("reads.bam");
    write_bam(&alignments, &[("ctg", reference.len())], &records);
    let options = Options {
        genome: Some(genome),
        outdir: Some(dir.0.clone()),
        ..options("bases")
    };
    let config = Config::new(options, Vec::new()).unwrap();
    let inputs = [
        (alignments.clone(), BamType::Frags, ReadType::Short),
        (alignments.clone(), BamType::Unpaired, ReadType::Pacbio),
    ];
    run(&config, inputs).unwrap();
    let expected = format!("{}A{}", &reference[..301], &reference[301..]);
    assert_eq!(polished(&dir), expected);
}

#[test]
fn deletions_across_chunks_are_called_as_a_whole() {
    let reference = random_bases(600);
    // Half of the reads have the deletion. Its length decides the call.
    let spanning: String = (0..12)
        .map(|i| {
            let (bases, quality) = (&reference[240..360], "I".repeat(120));
            format!("s{i}\t0\tctg\t241\t60\t120M\t*\t0\t0\t{bases}\t{quality}\n")
        })
        .collect();
    let records = spanning + &deletion_reads(&reference, 297, 20);
    let lengths = [600, 300].map(|chunksize| {
        let options = Options {
            chunksize,
            ..options("bases")
        };
        let dir = polish(&reference, &records, BamType::Unpaired, options).unwrap();
        polished(&dir).len()
    });
    assert_eq!(lengths, [580; 2]);
}

#[test]
fn an_index_is_not_taken_from_another_file() {
    let dir = Scratch::new();
    let path = dir.0.join("sample.bam");
    write_bam(&path, &[("ctg", 600)], "");
    let other = dir.0.join("sample.v2");
    fs::copy(&path, &other).unwrap();
    let open = |path: &Path| BamFile::new(path.into(), BamType::Frags, ReadType::Short);
    assert!(open(&path).is_ok());
    assert!(open(&other).is_err());
    fs::copy(path.with_extension("bai"), dir.0.join("sample.v2.bai")).unwrap();
    assert!(open(&other).is_ok());
}

#[test]
fn indexes_are_found_like_htsjdk() {
    let dir = Scratch::new();
    let path = dir.0.join("reads.bam");
    write_bam(&path, &[("ctg", 600)], "");
    let open = |path: PathBuf| BamFile::new(path, BamType::Frags, ReadType::Short);
    assert!(open(path.clone()).is_ok());
    #[cfg(unix)]
    {
        let staged = dir.0.join("staged");
        fs::create_dir(&staged).unwrap();
        std::os::unix::fs::symlink(&path, staged.join("link.bam")).unwrap();
        assert!(open(staged.join("link.bam")).is_ok());
    }
    fs::remove_file(path.with_extension("bai")).unwrap();
    assert!(open(path.clone()).is_err());
    let index = csi::binning_index::Index::builder()
        .set_reference_sequences(Vec::new())
        .build();
    csi::fs::write(path.with_extension("csi"), &index).unwrap();
    assert!(open(path).is_ok());
}

#[test]
fn ambiguity_codes_are_complemented() {
    assert_eq!(bases::reverse_complement(b"ACRNkB"), b"VmNYGT");
    assert!(!bases::base_match(b'A', b'-'));
    assert!(bases::base_match(b'R', b'A'));
}

#[cfg(feature = "cli")]
#[test]
fn repeated_options_use_the_last_value() {
    let reference = random_bases(600);
    let dir = Scratch::new();
    fs::write(dir.0.join("ref.fa"), format!(">ctg\n{reference}\n")).unwrap();
    write_bam(
        &dir.0.join("reads.bam"),
        &[("ctg", 600)],
        &deletion_reads(&reference, 300, 2),
    );
    let status = std::process::Command::new(env!("CARGO_BIN_EXE_pilon"))
        .current_dir(&dir.0)
        .args(["--genome", "ref.fa", "--unpaired", "reads.bam"])
        .args(["--unpaired", "reads.bam", "--vcf", "--vcf", "--flank", "-3"])
        .args(["--outdir", "", "--threads", "-1", "--defaultqual", "-5"])
        .args(["--output", "first", "--output", "second", "--fix", "bases,"])
        .stdout(std::process::Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
    assert!(dir.0.join("second.vcf").exists());
    assert!(!dir.0.join("first.vcf").exists());
    let vcf = fs::read_to_string(dir.0.join("second.vcf")).unwrap();
    assert!(vcf.contains("DP=24;"), "both BAMs should be read");
}

#[test]
fn typed_alignments_with_odd_operations_are_checked() {
    use noodles::sam::alignment::record::{
        cigar::{op::Kind, Op},
        Flags,
    };
    use pilon::alignment_batch::{AlignmentBatch, PileupRead};

    let header = "@SQ\tSN:ctg\tLN:600\n".parse().unwrap();
    let mut batch = AlignmentBatch::new(header);
    let mut push = |cigar: &[(Kind, usize)], bases: &[u8], end: i32| {
        let cigar: Vec<_> = cigar.iter().map(|&(kind, n)| Op::new(kind, n)).collect();
        batch.push(
            0,
            PileupRead {
                flags: Flags::SECONDARY,
                start: 5,
                end,
                insert: 0,
                mapq: 60,
                same_reference: false,
                cigar: &cigar,
                bases,
                qualities: &[],
            },
        )
    };
    let huge = usize::MAX;
    assert!(push(&[(Kind::Match, huge), (Kind::Match, 2)], b"A", 5).is_err());
    assert!(push(&[(Kind::SoftClip, huge), (Kind::Match, 1)], b"A", 5).is_err());
    assert!(push(&[(Kind::Match, 30)], b"", 34).is_ok());
}

#[test]
fn gzip_is_recognized_in_small_buffers() {
    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gzip.write_all(b">a\nACGT\n").unwrap();
    let bytes = gzip.finish().unwrap();
    let config = Config::new(Options::default(), Vec::new()).unwrap();
    let reader = std::io::BufReader::with_capacity(1, &bytes[..]);
    assert_eq!(
        GenomeFile::from_fasta(reader, &config).unwrap().genome_size,
        4
    );
}

#[test]
fn any_line_ending_is_accepted_in_fasta() {
    let expected = load(b">a x\nACGT\nAC\n>b\nGG\n").unwrap();
    assert_eq!(expected.len(), 2);
    assert_eq!(load(b">a x\rACGT\rAC\r>b\rGG\r").unwrap(), expected);
    assert_eq!(load(b">a x\r\nACGT\rAC\r\n>b\r\nGG").unwrap(), expected);
}

#[test]
fn errors_name_the_file() {
    let config = Config::new(Options::default(), Vec::new()).unwrap();
    let error = GenomeFile::new(Path::new("missing.fa"), &config)
        .err()
        .unwrap();
    assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
    assert!(error.to_string().starts_with("missing.fa: "));
}

/// A source that loses its connection at some point.
struct Lossy(Cursor<Vec<u8>>, u64);

impl std::io::Read for Lossy {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let left = self.1.saturating_sub(self.0.position()) as usize;
        if left == 0 {
            return Err(std::io::ErrorKind::UnexpectedEof.into());
        }
        let length = buffer.len().min(left);
        self.0.read(&mut buffer[..length])
    }
}

impl std::io::Seek for Lossy {
    fn seek(&mut self, position: std::io::SeekFrom) -> std::io::Result<u64> {
        self.0.seek(position)
    }
}

#[test]
fn a_lost_connection_is_not_the_end_of_a_bam() {
    let dir = Scratch::new();
    let reference = random_bases(60_000);
    let mut records = String::new();
    for start in (0..59_900).step_by(10) {
        let bases = &reference[start..start + 100];
        let place = start + 1;
        writeln!(
            records,
            "r{start}\t0\tctg\t{place}\t60\t100M\t*\t0\t0\t{bases}\t*"
        )
        .unwrap();
    }
    let path = dir.0.join("r.bam");
    write_bam(&path, &[("ctg", reference.len())], &records);
    let data = fs::read(&path).unwrap();
    let half = data.len() as u64 / 2;
    for fix in ["bases", "circles"] {
        let config = Config::new(options(fix), Vec::new()).unwrap();
        let index = bam::fs::index(&path).unwrap();
        let data = data.clone();
        // The first reader is only used for the header.
        let bam = BamFile::from_source(
            "lossy",
            index,
            BamType::Unpaired,
            ReadType::Short,
            move || Ok(Lossy(Cursor::new(data.clone()), half)),
        );
        let fasta = format!(">ctg\n{reference}\n");
        let mut genome = GenomeFile::from_fasta(fasta.as_bytes(), &config).unwrap();
        let result = genome.process_regions(&mut [bam.unwrap()], &config);
        let error = result
            .expect_err("the rest of the BAM is missing")
            .to_string();
        assert!(error.contains("lossy"), "{error}");
    }
}

#[test]
fn tracks_need_the_evidence_of_a_polished_reference() {
    let dir = Scratch::new();
    let reference = random_bases(400);
    let path = dir.0.join("r.bam");
    write_bam(&path, &[("ctg", 400)], &deletion_reads(&reference, 200, 2));
    for tracks in [false, true] {
        let options = Options {
            outdir: Some(dir.0.clone()),
            tracks,
            vcf: true,
            ..options("bases")
        };
        let config = Config::new(options, Vec::new()).unwrap();
        let fasta = format!(">ctg\n{reference}\n");
        let mut genome = GenomeFile::from_fasta(fasta.as_bytes(), &config).unwrap();
        let bam = BamFile::new(path.clone(), BamType::Unpaired, ReadType::Short).unwrap();
        genome.process_regions(&mut [bam], &config).unwrap();
        let region = &mut genome.regions[0].1[0];
        assert_eq!(region.coverage.is_empty(), !tracks);
        region.initialize_pileups(&config);
        assert_eq!(region.post_process(&[], &config).is_ok(), tracks);
        assert_eq!(
            Tracks::new(&genome, &config).standard_tracks().is_ok(),
            tracks
        );
        assert!(output(&dir, "pilon.vcf").lines().count() > 400);
    }
}

#[test]
fn the_vcf_shows_a_deletion_directly_after_an_n() {
    let reference = reference_with(300, "NNNNG");
    let bases = &reference[305..405];
    let quality = "I".repeat(110);
    // The first ten bases take the place of the Ns and the bases before them.
    let start = 295;
    let records: String = (0..12)
        .map(|i| {
            format!(
                "r{i}\t0\tctg\t{start}\t60\t10M1D100M\t*\t0\t0\t{}CATC{bases}\t{quality}\n",
                &reference[294..300]
            )
        })
        .collect();
    let options = Options {
        vcf: true,
        ..options("indels")
    };
    let dir = polish(&reference, &records, BamType::Unpaired, options).unwrap();
    let deletion = output(&dir, "pilon.vcf")
        .lines()
        .any(|line| line.starts_with("ctg\t304\t.\tNG\tN\t"));
    assert!(deletion);
}

#[test]
fn a_fix_mode_has_one_sign_at_most() {
    let fixes = |list: &str| Config::new(options(list), Vec::new()).map(|config| config.fix_list);
    assert!(!fixes("-snps").unwrap().contains(&"snps".into()));
    assert!(fixes("++snps").is_err());
}
