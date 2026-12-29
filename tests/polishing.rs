use std::{
    fs::{self, File},
    io::{self, Cursor},
    num::NonZeroUsize,
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicUsize, Ordering},
        Arc,
    },
};

#[cfg(feature = "cli")]
use std::process::Command;

use noodles::{
    bam,
    sam::{self, alignment::io::Write as _},
};
use pilon::{
    bam_file::{BamFile, BamType, ReadType},
    genome_file::GenomeFile,
    pilon::{polish_in_memory, Config, Options},
};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> io::Result<Self> {
        static COUNT: AtomicUsize = AtomicUsize::new(0);
        let nonce = COUNT.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("pilon-test-{}-{nonce}", std::process::id()));
        fs::create_dir(&path)?;
        Ok(Self(path))
    }
}

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_fixture(dir: &Path) -> io::Result<(PathBuf, PathBuf, String)> {
    let reference = dir.join("ref.fa");
    let bam_path = dir.join("reads.bam");
    let original = "ACGT".repeat(80);
    fs::write(&reference, format!(">ctg\n{original}\n"))?;

    let mut read = format!(
        "{}{}AA{}",
        &original[50..130],
        &original[133..170],
        &original[170..230]
    );
    read.replace_range(50..51, "G");
    let mut sam_text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:320\n".to_owned();
    use std::fmt::Write as _;
    for j in 0..8 {
        writeln!(
            sam_text,
            "r{j}\t0\tctg\t51\t60\t80M3D37M2I60M\t*\t0\t0\t{read}\t{}",
            "I".repeat(read.len())
        )
        .unwrap();
    }
    let mut reader = sam::io::Reader::new(Cursor::new(sam_text));
    let header = reader.read_header()?;
    {
        let mut writer = bam::io::Writer::new(File::create(&bam_path)?);
        writer.write_header(&header)?;
        for record in reader.records() {
            writer.write_alignment_record(&header, &record?)?;
        }
        writer.try_finish()?;
    }
    bam::bai::fs::write(bam_path.with_extension("bai"), &bam::fs::index(&bam_path)?)?;

    Ok((reference, bam_path, original))
}

#[cfg(feature = "cli")]
#[test]
fn shovill_base_mode_matches_pilon_124() -> io::Result<()> {
    let scratch = Scratch::new()?;
    let (reference, bam_path, original) = write_fixture(&scratch.0)?;
    let output = Command::new(env!("CARGO_BIN_EXE_pilon"))
        .arg("--genome")
        .arg(&reference)
        .arg("--unpaired")
        .arg(&bam_path)
        .args([
            "--changes",
            "--vcf",
            "--tracks",
            "--fix",
            "bases",
            "--minmq",
            "60",
            "--minqual",
            "3",
        ])
        .arg("--outdir")
        .arg(&scratch.0)
        .output()?;
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );

    assert_eq!(
        fs::read_to_string(scratch.0.join("pilon.changes"))?,
        "ctg:101 ctg_pilon:101 A G\nctg:131-133 ctg_pilon:131 GTA .\nctg:171 ctg_pilon:168-169 . AA\n"
    );

    let mut expected = original;
    expected.insert_str(170, "AA");
    expected.replace_range(130..133, "");
    expected.replace_range(100..101, "G");
    let fasta = fs::read_to_string(scratch.0.join("pilon.fasta"))?;
    assert_eq!(fasta.lines().next(), Some(">ctg_pilon"));
    assert_eq!(fasta.lines().skip(1).collect::<String>(), expected);

    let vcf = fs::read_to_string(scratch.0.join("pilon.vcf"))?;
    assert!(vcf
        .lines()
        .any(|line| line.starts_with("ctg\t101\t.\tA\tG\t")));
    assert!(vcf
        .lines()
        .any(|line| line.starts_with("ctg\t130\t.\tCGTA\tC\t")));
    assert!(vcf
        .lines()
        .any(|line| line.starts_with("ctg\t170\t.\tC\tCAA\t")));
    assert!(scratch.0.join("pilonPilon.bed").is_file());
    Ok(())
}

#[test]
fn memory_and_parallel_pileups_match_file_output() -> io::Result<()> {
    let scratch = Scratch::new()?;
    let (reference, bam_path, _) = write_fixture(&scratch.0)?;
    use noodles::sam::alignment::Record as _;
    use pilon::alignment_batch::{AlignmentBatch, PileupRead};

    let mut bam_reader = bam::io::reader::Builder.build_from_path(&bam_path)?;
    let header = bam_reader.read_header()?;
    let mut typed = AlignmentBatch::new(header.clone());
    for record in bam_reader.records() {
        let record = record?;
        let reference = record.reference_sequence_id().transpose()?.unwrap();
        let start = usize::from(record.alignment_start().transpose()?.unwrap()) as i32;
        let end = usize::from(record.alignment_end().transpose()?.unwrap()) as i32;
        typed.push(
            reference,
            PileupRead {
                flags: record.flags(),
                start,
                end,
                insert: record.template_length(),
                mapq: record
                    .mapping_quality()
                    .map_or(255, |q| i64::from(u8::from(q))),
                same_reference: Some(reference)
                    == record.mate_reference_sequence_id().transpose()?,
                cigar: &record.cigar().iter().collect::<io::Result<Vec<_>>>()?,
                bases: &record.sequence().iter().collect::<Vec<_>>(),
                qualities: &record.quality_scores().iter().collect::<Vec<_>>(),
            },
        )?;
    }

    let reference_bytes = fs::read(&reference)?;
    let bam_bytes: Arc<[u8]> = fs::read(&bam_path)?.into();
    let index = bam::bai::fs::read(bam_path.with_extension("bai"))?;
    let inputs = || {
        BamFile::from_bytes(
            "reads in memory",
            bam_bytes.clone(),
            index.clone(),
            BamType::Unpaired,
            ReadType::Short,
        )
    };
    let config = Config::new(
        Options {
            genome: Some(reference.clone()),
            outdir: Some(scratch.0.clone()),
            changes: true,
            fix: vec!["bases".into()],
            minmq: 60,
            minqual: 3,
            chunksize: 160,
            ..Options::default()
        },
        Vec::new(),
    )?;
    pilon::pilon::run(&config, [(bam_path, BamType::Unpaired, ReadType::Short)])?;
    let expected_fasta = fs::read(scratch.0.join("pilon.fasta"))?;
    let expected_changes = fs::read(scratch.0.join("pilon.changes"))?;
    assert_eq!(expected_changes,
        b"ctg:101 ctg_pilon:101 A G\nctg:131-133 ctg_pilon:131 GTA .\nctg:171 ctg_pilon:168-169 . AA\n"
    );

    let typed = BamFile::from_alignments("typed reads", typed, BamType::Unpaired, ReadType::Short);
    let from_typed = polish_in_memory(reference_bytes.as_slice(), vec![typed], &config)?;
    assert_eq!(from_typed.fasta, expected_fasta);
    assert_eq!(from_typed.changes, expected_changes);

    let collected = polish_in_memory(reference_bytes.as_slice(), vec![inputs()?], &config)?;
    assert_eq!(collected.fasta, expected_fasta);
    assert_eq!(collected.changes, expected_changes);

    let mut genome = GenomeFile::from_fasta(reference_bytes.as_slice(), &config)?;
    let mut fasta = Vec::new();
    let mut changes = Vec::new();
    let mut parallel_bams = [inputs()?];
    genome.polish_into_with_workers(
        &mut parallel_bams,
        &config,
        &mut fasta,
        &mut changes,
        NonZeroUsize::new(2).unwrap(),
    )?;
    assert_eq!(fasta, expected_fasta);
    assert_eq!(changes, expected_changes);

    let mut genome = GenomeFile::from_fasta(reference_bytes.as_slice(), &config)?;
    let mut serial_bams = [inputs()?];
    genome.polish_into(&mut serial_bams, &config, &mut io::sink(), &mut io::sink())?;
    let serial = &serial_bams[0];
    let parallel = &parallel_bams[0];
    assert!(serial.base_count > 0);
    assert_eq!(serial.base_count, parallel.base_count);
    assert!(serial.insert_fr.count > 0);
    for (serial_stats, parallel_stats) in [
        (&serial.insert_fr, &parallel.insert_fr),
        (&serial.insert_rf, &parallel.insert_rf),
    ] {
        assert_eq!(serial_stats.count, parallel_stats.count);
        assert_eq!(serial_stats.sum, parallel_stats.sum);
        assert_eq!(serial_stats.sum_sq, parallel_stats.sum_sq);
    }
    Ok(())
}
