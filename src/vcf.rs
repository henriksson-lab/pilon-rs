// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Vcf.scala (2026-12-13).

use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

use crate::{
    genome_region::{Fix, GenomeRegion},
    pilon::Config,
    region::Region,
    utils::create_file,
    version::VERSION,
};

pub struct Vcf {
    writer: BufWriter<File>,
}

impl Vcf {
    pub fn new(
        path: &Path,
        contigs: impl IntoIterator<Item = (String, usize)>,
        config: &Config,
    ) -> io::Result<Self> {
        let mut vcf = Self {
            writer: create_file(path)?,
        };
        vcf.write_header(contigs, config)?;
        Ok(vcf)
    }

    pub fn write_header(
        &mut self,
        contigs: impl IntoIterator<Item = (String, usize)>,
        config: &Config,
    ) -> io::Result<()> {
        writeln!(self.writer, "##fileformat=VCFv4.1")?;
        writeln!(
            self.writer,
            "##fileDate={}",
            chrono::Local::now().format("%Y%m%d")
        )?;
        writeln!(self.writer, "##source=\"{VERSION}\"")?;
        writeln!(self.writer, "##PILON=\"{}\"", config.command_args.join(" "))?;
        if let Some(path) = &config.options.genome {
            // Like Java, keep "." and ".." in the path.
            let path = if path.is_absolute() {
                path.clone()
            } else {
                // The directory can be gone, but the path is only informative.
                std::env::current_dir().map_or_else(|_| path.clone(), |dir| dir.join(path))
            };
            let mut path = path.to_string_lossy().into_owned();
            if cfg!(windows) {
                path = path.replace('\\', "/");
            }
            let mut uri = if cfg!(windows) && path.starts_with("//") {
                // A network share keeps its two slashes.
                String::from("file:////")
            } else if path.starts_with('/') {
                String::from("file:")
            } else {
                String::from("file:/")
            };
            for character in path.chars() {
                if character.is_ascii_alphanumeric()
                    || "/-_.~!$&'()*+,;=:@".contains(character)
                    || !(character.is_ascii()
                        || character.is_control()
                        || character.is_whitespace())
                {
                    if character != '/' || !uri.ends_with('/') {
                        uri.push(character);
                    }
                } else {
                    for byte in character.encode_utf8(&mut [0; 4]).bytes() {
                        uri.push_str(&format!("%{byte:02X}"));
                    }
                }
            }
            writeln!(self.writer, "##reference={uri}")?;
        }
        for (name, size) in contigs {
            writeln!(self.writer, "##contig=<ID={name},length={size}>")?;
        }
        self.writer.write_all(HEADER_BEFORE_QUALITY.as_bytes())?;
        self.writer.write_all(
            if config.options.vcfqe {
                QUALITY_EVIDENCE
            } else {
                QUALITY_PERCENT
            }
            .as_bytes(),
        )?;
        self.writer.write_all(HEADER_AFTER_QUALITY.as_bytes())
    }

    pub fn close(mut self) -> io::Result<()> {
        self.writer.flush()
    }

    pub fn write_record(
        &mut self,
        region: &GenomeRegion,
        index: usize,
        embedded: bool,
        indel_ok: bool,
        config: &Config,
    ) -> io::Result<()> {
        let mut loc = region.region.locus(index);
        let Some(pileup) = region.pileup_region.as_ref().map(|pileups| &pileups[index]) else {
            return Err(io::Error::other("the region has no pileups"));
        };
        let call = pileup.base_call(config.options.oldindel);
        let called = call.call_string(indel_ok);
        let depth = pileup.depth();
        let base_dp = call.base_sum;
        let alt_dp = call.alt_base_sum;
        let (reference, alternate, genotype, ref_dp, alt_dp) =
            if indel_ok && !embedded && call.indel() {
                let (from, to, p) = if call.is_deletion() {
                    (call.deletion, &[][..], pileup.del_pct())
                } else {
                    (&[][..], call.insertion, pileup.ins_pct())
                };
                let (reference, alternate);
                (loc, reference, alternate) = anchored(region, loc, from, to);
                // More reads can have an insertion than a base after it.
                let p = p.min(100);
                (
                    reference,
                    alternate,
                    if call.homo_indel { "1/1" } else { "0/1" },
                    100 - p,
                    p,
                )
            } else {
                let ref_base = region.ref_base(loc);
                let ref_b = char::from(ref_base).to_string();
                let base = char::from(call.base).to_string();
                if call.homo {
                    if ref_base == call.base || called == "N" {
                        (ref_b, base, "0/0", base_dp, alt_dp)
                    } else {
                        (ref_b, base, "1/1", alt_dp, base_dp)
                    }
                } else if ref_base == call.base {
                    (
                        ref_b,
                        char::from(call.alt_base).to_string(),
                        "0/1",
                        base_dp,
                        alt_dp,
                    )
                } else {
                    (ref_b, base, "0/1", alt_dp, base_dp)
                }
            };
        let mut filters = Vec::new();
        if embedded {
            filters.push("Del");
        }
        if !config.options.diploid && genotype == "0/1" {
            filters.push("Amb");
        }
        if depth < region.min_depth {
            filters.push("LowCov");
        }
        if filters.is_empty() {
            filters.push("PASS");
        }
        let filter = filters.join(";");
        // After a deletion, an N is a base that is left.
        let uncalled = alternate == "N" && reference.len() == 1;
        let alternate = if uncalled || alternate == reference {
            "."
        } else {
            &alternate
        };
        let ac = match genotype {
            "0/0" => 0,
            "0/1" => 1,
            _ => 2,
        };
        let af = if ref_dp + alt_dp > 0 && alternate != "." {
            let fraction = alt_dp as f32 / (ref_dp + alt_dp) as f32;
            (f64::from(fraction) * 100.0).round() as i32
        } else {
            0
        };
        let qual = if indel_ok && call.is_deletion() {
            String::from(".")
        } else {
            call.score.to_string()
        };
        let evidence = if config.options.vcfqe {
            format!("QE={}", pileup.qual_sum)
        } else {
            format!("QP={}", pileup.qual_sum.to_string_pct())
        };
        let dp = if embedded { pileup.count() } else { depth };
        let td = depth + i64::from(pileup.bad_pair);
        writeln!(self.writer, "{}\t{loc}\t.\t{reference}\t{alternate}\t{qual}\t{filter}\tDP={dp};TD={td};BQ={};MQ={};QD={};BC={};{evidence};PC={};IC={};DC={};XC={};AC={ac};AF={}.{:02}\tGT\t{genotype}",
            region.name(), pileup.mean_qual(), pileup.mean_mq(), call.q(), pileup.base_count,
            pileup.phys_cov, pileup.insertions, pileup.deletions, pileup.clips, af / 100, af % 100)?;
        if indel_ok && call.indel() && !embedded {
            self.write_record(
                region,
                index,
                call.is_deletion() && call.homo_indel,
                false,
                config,
            )?;
        }
        Ok(())
    }

    pub fn write_fix_record(
        &mut self,
        region: &GenomeRegion,
        (loc, from, to): &Fix,
    ) -> io::Result<()> {
        let end = loc + from.len() as i32 - 1;
        let (loc, reference, alternate) = anchored(region, *loc, from, to);
        let sv_len = to.len() as i32 - from.len() as i32;
        let kind = if sv_len < 0 { "DEL" } else { "INS" };
        let imprecise = if to.contains(&b'N') { ";IMPRECISE" } else { "" };
        writeln!(self.writer, "{}\t{loc}\t.\t{reference}\t{alternate}\t.\tPASS\tSVTYPE={kind};SVLEN={sv_len};END={end}{imprecise}\tGT\t1/1",
            region.name())
    }

    pub fn write_dup(&mut self, region: &GenomeRegion, dup: &Region) -> io::Result<()> {
        let loc = dup.start - 1;
        let reference = char::from(region.ref_base(loc));
        writeln!(self.writer, "{}\t{loc}\t.\t{reference}\t<DUP>\t.\tPASS\tSVTYPE=DUP;SVLEN={};END={};IMPRECISE\tGT\t./.",
            region.name(), dup.size(), dup.stop)
    }
}

/// Position, REF and ALT of an event, sharing the base before it as VCF requires.
/// An event at the first base of a contig shares the base after it instead.
fn anchored(region: &GenomeRegion, loc: i32, from: &[u8], to: &[u8]) -> (i32, String, String) {
    let text = |before: &[u8], event: &[u8], after: &[u8]| {
        String::from_utf8_lossy(&[before, event, after].concat()).into_owned()
    };
    if loc > 1 {
        let anchor = [region.ref_base(loc - 1)];
        return (loc - 1, text(&anchor, from, b""), text(&anchor, to, b""));
    }
    let next = region.contig_bases.get(from.len()).copied();
    let anchor: Vec<u8> = next.into_iter().collect();
    let alternate = text(b"", to, &anchor);
    (
        loc,
        text(b"", from, &anchor),
        if alternate.is_empty() {
            "<DEL>".into()
        } else {
            alternate
        },
    )
}

const HEADER_BEFORE_QUALITY: &str = concat!(
    "##FILTER=<ID=LowCov,Description=\"Low Coverage of good reads at location\">\n",
    "##FILTER=<ID=Amb,Description=\"Ambiguous evidence in haploid genome\">\n",
    "##FILTER=<ID=Del,Description=\"This base is in a deletion or change event from another record\">\n",
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Valid read depth; some reads may have been filtered\">\n",
    "##INFO=<ID=TD,Number=1,Type=Integer,Description=\"Total read depth including bad pairs\">\n",
    "##INFO=<ID=PC,Number=1,Type=Integer,Description=\"Physical coverage of valid inserts across locus\">\n",
    "##INFO=<ID=BQ,Number=1,Type=Integer,Description=\"Mean base quality at locus\">\n",
    "##INFO=<ID=MQ,Number=1,Type=Integer,Description=\"Mean read mapping quality at locus\">\n",
    "##INFO=<ID=QD,Number=1,Type=Integer,Description=\"Variant confidence/quality by depth\">\n",
    "##INFO=<ID=BC,Number=4,Type=Integer,Description=\"Count of As, Cs, Gs, Ts at locus\">\n",
);

const QUALITY_EVIDENCE: &str = "##INFO=<ID=QE,Number=4,Type=Integer,Description=\"Evidence for As, Cs, Gs, Ts weighted by Q & MQ at locus\">\n";

const QUALITY_PERCENT: &str = "##INFO=<ID=QP,Number=4,Type=Integer,Description=\"Percentage of As, Cs, Gs, Ts weighted by Q & MQ at locus\">\n";

const HEADER_AFTER_QUALITY: &str = concat!(
    "##INFO=<ID=IC,Number=1,Type=Integer,Description=\"Number of reads with insertion here\">\n",
    "##INFO=<ID=DC,Number=1,Type=Integer,Description=\"Number of reads with deletion here\">\n",
    "##INFO=<ID=XC,Number=1,Type=Integer,Description=\"Number of reads clipped here\">\n",
    "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">\n",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Fraction of evidence in support of alternate allele(s)\">\n",
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n",
    "##INFO=<ID=SVLEN,Number=.,Type=String,Description=\"Difference in length between REF and ALT alleles\">\n",
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the variant described in this record\">\n",
    "##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description=\"Imprecise change from local reassembly (ALT contains Ns)\">\n",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n",
    "##FORMAT=<ID=AD,Number=.,Type=String,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n",
    "##FORMAT=<ID=DP,Number=1,Type=String,Description=\"Approximate read depth; some reads may have been filtered\">\n",
    "##ALT=<ID=DUP,Description=\"Possible segmental duplication\">\n",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n",
);
