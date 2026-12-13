use std::{
    fs::{self, File},
    io::{self, Cursor},
    path::PathBuf,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

use noodles::{
    bam,
    sam::{self, alignment::io::Write as _},
};

struct Scratch(PathBuf);

impl Scratch {
    fn new() -> io::Result<Self> {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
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

#[test]
fn shovill_base_mode_matches_pilon_124() -> io::Result<()> {
    let scratch = Scratch::new()?;
    let reference = scratch.0.join("ref.fa");
    let bam_path = scratch.0.join("reads.bam");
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
