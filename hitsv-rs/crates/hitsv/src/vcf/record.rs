//! Borrow the eight fixed VCF columns and keep the sample tail unsplit.
//! Wide cohort inputs should not allocate a column vector for every call.
use anyhow::{Context, Result, ensure};

pub struct Record<'a> {
    pub chrom: &'a str,
    /// Zero-based start, including the anchor.
    pub pos: usize,
    pub reference: &'a str,
    pub alternate: &'a str,
    pub qual: &'a str,
    pub filter: &'a str,
    info: &'a str,
    format: Option<&'a str>,
    samples: Option<&'a str>,
}

impl<'a> Record<'a> {
    pub fn parse(line: &'a str) -> Result<Self> {
        let mut columns = line.splitn(10, '\t');
        let mut required = || columns.next().context("expected eight VCF columns");
        let chrom = required()?;
        let position = required()?;
        let _id = required()?;
        let reference = required()?;
        let alternate = required()?;
        let qual = required()?;
        let filter = required()?;
        let info = required()?;
        ensure!(
            !chrom.is_empty() && !reference.is_empty() && !alternate.is_empty(),
            "empty VCF chromosome or allele"
        );
        let pos = position
            .parse::<usize>()?
            .checked_sub(1)
            .context("VCF POS must be positive")?;
        Ok(Self {
            chrom,
            pos,
            reference,
            alternate,
            qual,
            filter,
            info,
            format: columns.next(),
            samples: columns.next(),
        })
    }
    pub fn info(&self, tag: &str) -> Option<&'a str> {
        self.info.split(';').find_map(|item| {
            let (key, val) = item.split_once('=').unwrap_or((item, ""));
            (key == tag).then_some(val)
        })
    }

    /// Resolve FORMAT once, then visit all samples in header order. Missing
    /// tags still yield one None per sample so IDs cannot shift.
    pub fn sample_values(&self, tag: &str) -> impl Iterator<Item = Option<&'a str>> {
        let field = self
            .format
            .and_then(|f| f.split(':').position(|k| k == tag));
        self.samples
            .into_iter()
            .flat_map(|s| s.split('\t'))
            .map(move |sample| sample.split(':').nth(field?).filter(|v| *v != "."))
    }

    pub fn sample(&self, index: usize, tag: &str) -> Option<&'a str> {
        self.sample_values(tag).nth(index)?
    }

    pub fn length(&self) -> Result<i64> {
        if let Some(s) = self.info("SVLEN").filter(|&x| x != ".") {
            let n = s.split(',').next().context("empty SVLEN")?.parse::<i64>()?;
            ensure!(n.unsigned_abs() <= i32::MAX as u64, "SVLEN too large");
            if self.info("SVTYPE") == Some("DEL") {
                return Ok(-n.abs());
            }
            return Ok(n);
        }
        if self.alternate.starts_with('<') {
            let end = self
                .info("END")
                .context("symbolic allele without SVLEN or END")?
                .parse::<usize>()?;
            let span = end.checked_sub(self.pos + 1).context("END before POS")?;
            let len = i64::from(i32::try_from(span).context("symbolic span too large")?);
            return Ok(if self.alternate == "<DEL>" { -len } else { len });
        }
        Ok(self.alternate.len() as i64 - self.reference.len() as i64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn fields_by_name() -> Result<()> {
        let r = Record::parse(
            "chr5\t5\t.\tG\t<DEL>\t10\tPASS\tSVTYPE=DEL;VNTR;END=82\tSR:GT\t9,8,1:1|0",
        )?;
        assert_eq!(r.info("VNTR"), Some(""));
        assert_eq!(r.sample(0, "GT"), Some("1|0"));
        assert_eq!(r.length()?, -77);
        let bad = Record::parse("chr5\t5\t.\tG\t<DEL>\t10\tPASS\tEND=18446744073709551615")?;
        assert!(bad.length().is_err());
        assert!(Record::parse("chr5\t0\t.\tG\tA\t10\tPASS\t.").is_err());
        Ok(())
    }

    #[test]
    fn missing_values_keep_sample_positions() -> Result<()> {
        let r = Record::parse("1\t1\t.\tA\tC\t.\t.\t.\tSR:GT\t1:1|0\t2:.\t.\t4:0/1")?;
        assert_eq!(
            r.sample_values("GT").collect::<Vec<_>>(),
            [Some("1|0"), None, None, Some("0/1")]
        );
        assert_eq!(r.sample_values("DP").collect::<Vec<_>>(), [None; 4]);
        assert_eq!(r.sample(3, "SR"), Some("4"));
        assert_eq!(r.sample(4, "SR"), None);
        assert_eq!(
            Record::parse("1\t1\t.\tA\tC\t.\t.\t.")?
                .sample_values("GT")
                .count(),
            0
        );
        Ok(())
    }
}
