//! The summary files, in the formats of DeDup 0.13.0 so that MultiQC and pipelines such as
//! nf-core/eager read them unchanged: `<name>.log`, `<name>.hist` and `<name>.dedup.json`.

use std::fmt::Write;

use crate::dedup::Counts;

/// Read counts of one run.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Summary {
    /// Every record in the input.
    pub total: u64,
    /// Primary alignments of mapped reads: the reads that are deduplicated.
    pub mapped: u64,
    pub counts: Counts,
}

impl Summary {
    /// Removed reads / mapped reads; 0 without mapped reads.
    pub fn duplication_rate(&self) -> f64 {
        if self.mapped == 0 {
            0.0
        } else {
            self.counts.removed() as f64 / self.mapped as f64
        }
    }

    /// Mapped reads before deduplication / mapped reads after it (DeDup issue #20); 0 without
    /// mapped reads or if every read was removed.
    pub fn cluster_factor(&self) -> f64 {
        let kept = self.mapped - self.counts.removed();
        if self.mapped == 0 || kept == 0 {
            0.0
        } else {
            self.mapped as f64 / kept as f64
        }
    }

    /// `<name>.log`
    pub fn log(&self, input_file_name: &str) -> String {
        let c = &self.counts;
        format!(
            "Input file: {input_file_name}\nTotal reads: {}\nMapped reads: {}\nReverse removed: {}\nForward removed: {}\nMerged removed: {}\nTotal removed: {}\nDuplication Rate: {}",
            self.total,
            self.mapped,
            c.removed_reverse,
            c.removed_forward,
            c.removed_merged,
            c.removed(),
            two_decimals(self.duplication_rate())
        )
    }

    /// `<name>.hist`: for each size from 1 to the largest, the number of merged-read groups of
    /// that size, tab-separated. Empty if there were no merged reads.
    pub fn histogram(&self) -> String {
        let sizes = &self.counts.group_sizes;
        let mut s = String::new();
        if let Some((&max, _)) = sizes.last_key_value() {
            for size in 1..=max {
                let _ = writeln!(s, "{size}\t{}", sizes.get(&size).copied().unwrap_or(0));
            }
        }
        s
    }

    /// `<name>.dedup.json`, with the keys in the order DeDup writes them. The rates are strings,
    /// as in DeDup.
    pub fn json(&self, sample_name: &str) -> String {
        let c = &self.counts;
        let q = |s: &str| serde_json::to_string(s).expect("a string serializes");
        format!(
            r#"{{
  "metadata": {{
    "tool_name": "dedup-rs",
    "version": {},
    "sample_name": {}
  }},
  "metrics": {{
    "total_reads": {},
    "mapped_reads": {},
    "merged_removed": {},
    "forward_removed": {},
    "total_removed": {},
    "reverse_removed": {},
    "dup_rate": {},
    "clusterfactor": {}
  }}
}}"#,
            q(env!("CARGO_PKG_VERSION")),
            q(sample_name),
            self.total,
            self.mapped,
            c.removed_merged,
            c.removed_forward,
            c.removed(),
            c.removed_reverse,
            q(&two_decimals(self.duplication_rate())),
            q(&two_decimals(self.cluster_factor())),
        )
    }

    /// The lines printed at the end of a run.
    pub fn text(&self) -> String {
        let c = &self.counts;
        format!(
            "Total reads: {}\nMapped reads: {}\nMerged removed: {}\nForward removed: {}\nReverse removed: {}\nTotal removed: {}\nDuplication rate: {}\n",
            self.total,
            self.mapped,
            c.removed_merged,
            c.removed_forward,
            c.removed_reverse,
            c.removed(),
            two_decimals(self.duplication_rate())
        )
    }
}

/// At most two decimals, without trailing zeros, rounded half to even: Java's
/// `DecimalFormat("##.##")` as DeDup uses it (0.2 -> "0.2", 0 -> "0", 1.236 -> "1.24").
pub fn two_decimals(x: f64) -> String {
    // Rust formats the exact binary value and rounds ties to even, as DecimalFormat does.
    let s = format!("{x:.2}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() || s == "-0" {
        "0".to_string()
    } else {
        s.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn summary() -> Summary {
        Summary {
            total: 20,
            mapped: 20,
            counts: Counts {
                removed_merged: 4,
                removed_forward: 0,
                removed_reverse: 0,
                group_sizes: BTreeMap::from([(1, 14), (3, 2)]),
            },
        }
    }

    #[test]
    fn two_decimals_like_decimal_format() {
        assert_eq!(two_decimals(0.0), "0");
        assert_eq!(two_decimals(0.2), "0.2");
        assert_eq!(two_decimals(1.2), "1.2");
        assert_eq!(two_decimals(1.0), "1");
        assert_eq!(two_decimals(1.0 / 3.0), "0.33");
        assert_eq!(two_decimals(2.0 / 3.0), "0.67");
        assert_eq!(two_decimals(0.125), "0.12");
        assert_eq!(two_decimals(0.375), "0.38");
        assert_eq!(two_decimals(0.999), "1");
        assert_eq!(two_decimals(12.345), "12.35"); // 12.3450000000000006394884621841
    }

    #[test]
    fn log_as_dedup_writes_it() {
        assert_eq!(
            summary().log("x.sorted.bam"),
            "Input file: x.sorted.bam\nTotal reads: 20\nMapped reads: 20\nReverse removed: 0\nForward removed: 0\nMerged removed: 4\nTotal removed: 4\nDuplication Rate: 0.2"
        );
    }

    #[test]
    fn histogram_as_dedup_writes_it() {
        assert_eq!(summary().histogram(), "1\t14\n2\t0\n3\t2\n");
        assert_eq!(Summary::default().histogram(), "");
    }

    #[test]
    fn json_as_dedup_writes_it() {
        let j = summary().json("x.sorted.bam");
        let v: serde_json::Value = serde_json::from_str(&j).unwrap();
        assert_eq!(v["metrics"]["dup_rate"], "0.2");
        assert_eq!(v["metrics"]["clusterfactor"], "1.25");
        assert_eq!(v["metrics"]["total_removed"], 4);
        assert_eq!(v["metadata"]["sample_name"], "x.sorted.bam");
        assert!(j.starts_with("{\n  \"metadata\": {\n    \"tool_name\": \"dedup-rs\",\n"));
    }

    #[test]
    fn rates_without_mapped_reads_are_zero() {
        let s = Summary {
            total: 3,
            ..Summary::default()
        };
        assert_eq!(s.duplication_rate(), 0.0);
        assert_eq!(s.cluster_factor(), 0.0);
    }
}
