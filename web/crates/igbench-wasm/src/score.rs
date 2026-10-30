//! Allele / span kernels matching IgBench.jl `src/match.jl`.

pub fn call_field_empty(field: &str) -> bool {
    let s = field.trim();
    s.is_empty() || s == "NA" || s == "."
}

pub fn parse_allele_calls(field: &str) -> Vec<&str> {
    let s = field.trim();
    if s.is_empty() || s == "NA" || s == "." {
        return Vec::new();
    }
    let mut out = Vec::new();
    for p in s.split(',') {
        let t = p.trim();
        if !t.is_empty() && !out.contains(&t) {
            out.push(t);
        }
    }
    out
}

/// Both empty → 1. Empty gold + pred call → 0. Empty pred + gold call → 0.
/// Full-string match → 1. Else any comma token overlap → 1 / n_pred.
pub fn allele_score(pred: &str, gold: &str) -> f64 {
    let g_empty = call_field_empty(gold);
    let p_empty = call_field_empty(pred);
    if g_empty && p_empty {
        return 1.0;
    }
    if g_empty || p_empty {
        return 0.0;
    }
    let p = pred.trim();
    let g = gold.trim();
    if p == g {
        return 1.0;
    }
    let preds = parse_allele_calls(p);
    if preds.is_empty() {
        return 0.0;
    }
    let golds = parse_allele_calls(g);
    if golds.is_empty() {
        return 0.0;
    }
    if preds.iter().any(|t| golds.contains(t)) {
        1.0 / preds.len() as f64
    } else {
        0.0
    }
}

#[derive(Clone, Copy)]
pub struct Span {
    pub start: i32,
    pub stop: i32,
}

impl Span {
    pub fn empty() -> Self {
        Self { start: 0, stop: -1 }
    }

    pub fn is_empty(self) -> bool {
        self.stop < self.start
    }

    pub fn len(self) -> i32 {
        if self.is_empty() {
            0
        } else {
            self.stop - self.start + 1
        }
    }
}

pub fn span_iou(pred: Span, gold: Span) -> f64 {
    if gold.is_empty() {
        return f64::NAN;
    }
    if pred.is_empty() {
        return 0.0;
    }
    let inter = (pred.stop.min(gold.stop) - pred.start.max(gold.start) + 1).max(0);
    let union = pred.len() + gold.len() - inter;
    if union == 0 {
        0.0
    } else {
        inter as f64 / union as f64
    }
}

pub fn span_exact(pred: Span, gold: Span) -> f64 {
    if gold.is_empty() {
        return f64::NAN;
    }
    if pred.is_empty() {
        return 0.0;
    }
    if pred.start == gold.start && pred.stop == gold.stop {
        1.0
    } else {
        0.0
    }
}

pub fn span_start(pred: Span, gold: Span) -> f64 {
    if gold.is_empty() {
        return f64::NAN;
    }
    if pred.is_empty() {
        return 0.0;
    }
    if pred.start == gold.start {
        1.0
    } else {
        0.0
    }
}

pub fn span_end(pred: Span, gold: Span) -> f64 {
    if gold.is_empty() {
        return f64::NAN;
    }
    if pred.is_empty() {
        return 0.0;
    }
    if pred.stop == gold.stop {
        1.0
    } else {
        0.0
    }
}

/// Interval end match. Same as [`span_end`].
pub fn span_stop(pred: Span, gold: Span) -> f64 {
    span_end(pred, gold)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn allele_both_empty() {
        assert_eq!(allele_score("", ""), 1.0);
        assert_eq!(allele_score("NA", "."), 1.0);
    }

    #[test]
    fn allele_partial() {
        assert_eq!(allele_score("A,B", "A"), 0.5);
        assert_eq!(allele_score("A/B", "A"), 0.0);
    }
}
