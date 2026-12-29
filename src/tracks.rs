// SPDX-License-Identifier: GPL-2.0-only
// Rust translation of Pilon 1.24 Tracks.scala (2026-12-13).

use std::io::{self, Write};

use crate::{
    genome_file::GenomeFile, genome_region::GenomeRegion, normal_distribution::NormalDistribution,
    pilon::Config, region::Region, utils::create_file,
};

pub struct Tracks<'a> {
    pub reference: &'a GenomeFile,
    pub config: &'a Config,
}

impl<'a> Tracks<'a> {
    pub fn new(reference: &'a GenomeFile, config: &'a Config) -> Self {
        Self { reference, config }
    }

    pub fn standard_tracks(&self) -> io::Result<()> {
        self.make_bed_track("Pilon.bed", "Pilon", "")?;
        self.changes_track("Changes.wig")?;
        self.unconfirmed_track("Unconfirmed.wig")?;
        self.copy_number_track("CopyNumber.wig")?;
        self.coverage_track("Coverage.wig")?;
        self.bad_coverage_track("BadCoverage.wig")?;
        self.pct_bad_track("PctBad.wig")?;
        self.delta_coverage_track("DeltaCoverage.wig", 100)?;
        self.dip_coverage_track("DipCoverage.wig", 100)?;
        self.physical_coverage_track("PhysicalCoverage.wig")?;
        self.clipped_alignment_track("ClippedAlignments.wig")?;
        self.weighted_qual_track("WeightedQual.wig")?;
        self.weighted_mq_track("WeightedMq.wig")?;
        self.gc_track("GC.wig")
    }

    fn check_evidence(&self) -> io::Result<()> {
        let mut regions = self.reference.regions.iter().flat_map(|(_, part)| part);
        regions.try_for_each(GenomeRegion::check_evidence)
    }

    pub fn changes_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Changes", |r, i| i32::from(r.changed[i]), "")
    }

    pub fn unconfirmed_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Unconfirmed", |r, i| i32::from(!r.confirmed[i]), "")
    }

    pub fn copy_number_track(&self, file: &str) -> io::Result<()> {
        self.make_track(
            file,
            "Copy Number",
            |r, i| i32::from(r.copy_number[i]) - 1,
            "",
        )
    }

    pub fn kmer_copy_number_track(&self, file: &str) -> io::Result<()> {
        self.make_region_track(
            file,
            "Kmer Copy Number",
            |r| {
                let copy_number = r.kmer_copy_number(self.config.options.k);
                move |i| (copy_number[i] - 1).max(0)
            },
            "",
        )
    }

    pub fn coverage_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Coverage", |r, i| r.coverage[i], "")
    }

    pub fn frag_coverage_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Frag Coverage", |r, i| r.frag_coverage[i], "")
    }

    pub fn coverage_track_sd(&self, file: &str) -> io::Result<()> {
        self.make_region_track(
            file,
            "Coverage SD",
            |region| sd_track(&region.coverage),
            "viewLimits=-30:30",
        )
    }

    pub fn bad_coverage_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Bad Coverage", |r, i| r.bad_coverage[i], "")
    }

    pub fn bad_coverage_track_sd(&self, file: &str) -> io::Result<()> {
        self.make_region_track(
            file,
            "Bad Coverage SD",
            |region| sd_track(&region.bad_coverage),
            "viewLimits=-30:30",
        )
    }

    pub fn delta_coverage_track(&self, file: &str, radius: usize) -> io::Result<()> {
        self.make_track(
            file,
            "Delta Coverage",
            |r, i| r.delta_coverage(i, radius),
            "",
        )
    }

    pub fn dip_coverage_track(&self, file: &str, radius: usize) -> io::Result<()> {
        self.make_track(file, "Dip Coverage", |r, i| r.dip_coverage(i, radius), "")
    }

    pub fn physical_coverage_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Physical Coverage", |r, i| r.phys_coverage[i], "")
    }

    pub fn physical_coverage_track_sd(&self, file: &str) -> io::Result<()> {
        self.make_region_track(
            file,
            "Physical Coverage SD",
            |region| sd_track(&region.phys_coverage),
            "viewLimits=-30:30",
        )
    }

    pub fn gc_track(&self, file: &str) -> io::Result<()> {
        self.make_track(
            file,
            "GC",
            |r, i| i32::from(r.gc[i]),
            "graphType=heatmap midRange=35:65 midColor=0,255,0",
        )
    }

    pub fn insert_size_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Insert Size", |r, i| r.insert_size[i], "")
    }

    pub fn insert_size_track_sd(&self, file: &str) -> io::Result<()> {
        self.make_region_track(
            file,
            "Insert Size SD",
            |region| sd_track(&region.insert_size),
            "viewLimits=-30:30",
        )
    }

    pub fn pct_bad_track(&self, file: &str) -> io::Result<()> {
        self.make_track(
            file,
            "Pct Bad",
            |r, i| {
                let good = r.coverage[i];
                let bad = r.bad_coverage[i];
                if good + bad > 0 {
                    bad * 100 / (good + bad)
                } else {
                    0
                }
            },
            "",
        )
    }

    pub fn weighted_mq_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Weighted MQ", |r, i| i32::from(r.weighted_mq[i]), "")
    }

    pub fn weighted_qual_track(&self, file: &str) -> io::Result<()> {
        self.make_track(
            file,
            "Weighted Qual",
            |r, i| i32::from(r.weighted_qual[i]),
            "",
        )
    }

    pub fn clipped_alignment_track(&self, file: &str) -> io::Result<()> {
        self.make_track(file, "Clipped Alignments", |r, i| r.clips[i], "")
    }

    pub fn make_track(
        &self,
        file: &str,
        name: &str,
        value: impl Fn(&GenomeRegion, usize) -> i32,
        opts: &str,
    ) -> io::Result<()> {
        self.make_region_track(file, name, |region| |index| value(region, index), opts)
    }

    fn make_region_track<F: Fn(usize) -> i32>(
        &self,
        file: &str,
        name: &str,
        values: impl Fn(&'a GenomeRegion) -> F,
        opts: &str,
    ) -> io::Result<()> {
        self.check_evidence()?;
        let path = self.config.output_file(file);
        logln!("Creating {name} track in file {}", path.display());
        let mut writer = create_file(path)?;
        write!(
            writer,
            "track type=wiggle_0 graphType=line color=0,0,255 altColor=255,0,0 name=\"{name}\""
        )?;
        if !opts.is_empty() {
            write!(writer, " {opts}")?;
        }
        writeln!(writer)?;
        for (chrom, regions) in &self.reference.regions {
            for region in regions {
                writeln!(
                    writer,
                    "fixedStep chrom={chrom} start={} step=1",
                    region.region.start
                )?;
                let value = values(region);
                for i in 0..region.size() {
                    writeln!(writer, "{}", value(i))?;
                }
            }
        }
        writer.flush()
    }

    pub fn regions_to_bed(
        regions: &[Region],
        name: &str,
        writer: &mut impl Write,
        rgb: &str,
    ) -> io::Result<()> {
        for region in regions {
            let start = region.start - 1;
            let stop = region.stop;
            writeln!(
                writer,
                "{}\t{start}\t{stop}\t{name}\t0\t+\t{start}\t{stop}\t{rgb}",
                region.name
            )?;
        }
        Ok(())
    }

    pub fn make_bed_track(&self, file: &str, name: &str, opts: &str) -> io::Result<()> {
        self.check_evidence()?;
        let path = self.config.output_file(file);
        logln!("Creating {name} track in file {}", path.display());
        let mut writer = create_file(path)?;
        write!(
            writer,
            "track description=\"Issues found by Pilon\" name=\"{name}\""
        )?;
        if !opts.is_empty() {
            write!(writer, " {opts}")?;
        }
        writeln!(writer)?;
        for (_, regions) in &self.reference.regions {
            for r in regions {
                for (regions, label, rgb) in [
                    (r.unconfirmed_regions(), "?", "0,128,128"),
                    (r.change_regions(), "X", "255,0,0"),
                    (r.low_coverage_regions(), "LowCov", "128,0,128"),
                    (r.possible_collapsed_repeats(), "Copy#", "128,128,0"),
                    (r.duplication_events(), "Duplication", "255,128,0"),
                    (r.gaps(), "Gap", "0,0,0"),
                    (r.possible_breaks(), "Break", "255,0,255"),
                ] {
                    Self::regions_to_bed(&regions, label, &mut writer, rgb)?;
                }
                for (region, outcome) in &r.reassembly_fixes {
                    Self::regions_to_bed(
                        std::slice::from_ref(region),
                        outcome,
                        &mut writer,
                        "0,128,0",
                    )?;
                }
            }
        }
        writer.flush()
    }
}

fn sd_track(values: &[i32]) -> impl Fn(usize) -> i32 + '_ {
    let dist = NormalDistribution::new(values, 2);
    move |i| dist.to_sigma_10x(f64::from(values[i]))
}
