use std::io::Write;

#[derive(Debug, Default, Clone)]
pub struct TrimStats {
    pub reads_input: u64,
    pub reads_surviving_both: u64,
    pub reads_surviving_forward: u64,
    pub reads_surviving_reverse: u64,
}

impl TrimStats {
    #[inline]
    pub fn merge(&mut self, other: &TrimStats) {
        self.reads_input += other.reads_input;
        self.reads_surviving_both += other.reads_surviving_both;
        self.reads_surviving_forward += other.reads_surviving_forward;
        self.reads_surviving_reverse += other.reads_surviving_reverse;
    }

    #[inline]
    pub fn log_se(&mut self, survived: bool) {
        self.reads_input += 1;
        if survived {
            self.reads_surviving_forward += 1;
        }
    }

    #[inline]
    pub fn log_pe(&mut self, keep_f: bool, keep_r: bool) {
        self.reads_input += 1;
        match (keep_f, keep_r) {
            (true, true) => self.reads_surviving_both += 1,
            (true, false) => self.reads_surviving_forward += 1,
            (false, true) => self.reads_surviving_reverse += 1,
            (false, false) => {}
        }
    }

    pub fn format_se(&self, summary_writer: Option<&mut dyn Write>) -> String {
        let dropped = self.reads_input.saturating_sub(self.reads_surviving_forward);
        let pct = |n: u64| -> f64 {
            if self.reads_input == 0 {
                f64::NAN
            } else {
                (100.0 * n as f64) / self.reads_input as f64
            }
        };
        let surv_pct = pct(self.reads_surviving_forward);
        let drop_pct = pct(dropped);

        if let Some(w) = summary_writer {
            let _ = writeln!(w, "Input Reads: {}", self.reads_input);
            let _ = writeln!(w, "Surviving Reads: {}", self.reads_surviving_forward);
            let _ = writeln!(w, "Surviving Read Percent: {:.2}", surv_pct);
            let _ = writeln!(w, "Dropped Reads: {}", dropped);
            let _ = writeln!(w, "Dropped Read Percent: {:.2}", drop_pct);
        }

        format!(
            "Input Reads: {} Surviving: {} ({:.2}%) Dropped: {} ({:.2}%)",
            self.reads_input, self.reads_surviving_forward, surv_pct, dropped, drop_pct
        )
    }

    pub fn format_pe(&self, summary_writer: Option<&mut dyn Write>) -> String {
        let dropped = self
            .reads_input
            .saturating_sub(self.reads_surviving_both)
            .saturating_sub(self.reads_surviving_forward)
            .saturating_sub(self.reads_surviving_reverse);
        let pct = |n: u64| -> f64 {
            if self.reads_input == 0 {
                f64::NAN
            } else {
                (100.0 * n as f64) / self.reads_input as f64
            }
        };
        let both_pct = pct(self.reads_surviving_both);
        let fwd_pct = pct(self.reads_surviving_forward);
        let rev_pct = pct(self.reads_surviving_reverse);
        let drop_pct = pct(dropped);

        if let Some(w) = summary_writer {
            let _ = writeln!(w, "Input Read Pairs: {}", self.reads_input);
            let _ = writeln!(w, "Both Surviving Reads: {}", self.reads_surviving_both);
            let _ = writeln!(w, "Both Surviving Read Percent: {:.2}", both_pct);
            let _ = writeln!(
                w,
                "Forward Only Surviving Reads: {}",
                self.reads_surviving_forward
            );
            let _ = writeln!(w, "Forward Only Surviving Read Percent: {:.2}", fwd_pct);
            let _ = writeln!(
                w,
                "Reverse Only Surviving Reads: {}",
                self.reads_surviving_reverse
            );
            let _ = writeln!(w, "Reverse Only Surviving Read Percent: {:.2}", rev_pct);
            let _ = writeln!(w, "Dropped Reads: {}", dropped);
            let _ = writeln!(w, "Dropped Read Percent: {:.2}", drop_pct);
        }

        format!(
            "Input Read Pairs: {} Both Surviving: {} ({:.2}%) Forward Only Surviving: {} ({:.2}%) Reverse Only Surviving: {} ({:.2}%) Dropped: {} ({:.2}%)",
            self.reads_input,
            self.reads_surviving_both,
            both_pct,
            self.reads_surviving_forward,
            fwd_pct,
            self.reads_surviving_reverse,
            rev_pct,
            dropped,
            drop_pct
        )
    }
}
