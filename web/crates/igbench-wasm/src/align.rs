//! Overlap (ends-free) alignment matching IgBench.jl `src/msa.jl`.

const MATCH: i32 = 2;
const MISMATCH: i32 = -1;
const GAP: i32 = -2;

fn upper_ascii(s: &str) -> Vec<u8> {
    s.bytes().map(|b| b.to_ascii_uppercase()).collect()
}

fn match_line(q: &[u8], s: &[u8]) -> Vec<u8> {
    q.iter()
        .zip(s.iter())
        .map(|(qc, sc)| {
            if *qc == *sc && *qc != b'-' {
                b'|'
            } else if *qc == b'-' || *sc == b'-' {
                b' '
            } else {
                b'.'
            }
        })
        .collect()
}

/// Overlap alignment: internal gaps penalized, end gaps free.
/// Unused prefixes/suffixes are still emitted so both sequences appear in full.
pub fn overlap_align(a: &str, b: &str) -> (String, String, String) {
    let q = upper_ascii(a);
    let s = upper_ascii(b);
    let n = q.len();
    let m = s.len();
    if n == 0 {
        let dash = vec![b'-'; m];
        return (
            String::from_utf8(dash).unwrap(),
            String::from_utf8(s).unwrap(),
            String::new(),
        );
    }
    if m == 0 {
        let dash = vec![b'-'; n];
        return (
            String::from_utf8(q).unwrap(),
            String::from_utf8(dash).unwrap(),
            String::new(),
        );
    }

    let mut f = vec![0i32; (n + 1) * (m + 1)];
    let mut ptr = vec![0u8; (n + 1) * (m + 1)];
    let ix = |i: usize, j: usize| i * (m + 1) + j;
    ptr[ix(0, 0)] = 0x03;
    for j in 1..=m {
        f[ix(0, j)] = 0;
        ptr[ix(0, j)] = 0x03;
    }
    for i in 1..=n {
        f[ix(i, 0)] = 0;
        ptr[ix(i, 0)] = 0x03;
    }
    for i in 1..=n {
        let qi = q[i - 1];
        for j in 1..=m {
            let sj = s[j - 1];
            let sub = if qi == sj { MATCH } else { MISMATCH };
            let diag = f[ix(i - 1, j - 1)] + sub;
            let up = f[ix(i - 1, j)] + GAP;
            let left = f[ix(i, j - 1)] + GAP;
            if diag >= up && diag >= left {
                f[ix(i, j)] = diag;
                ptr[ix(i, j)] = 0x00;
            } else if up >= left {
                f[ix(i, j)] = up;
                ptr[ix(i, j)] = 0x01;
            } else {
                f[ix(i, j)] = left;
                ptr[ix(i, j)] = 0x02;
            }
        }
    }

    let mut best = i32::MIN;
    let mut bi = n;
    let mut bj = m;
    for j in 0..=m {
        let sc = f[ix(n, j)];
        if sc >= best {
            best = sc;
            bi = n;
            bj = j;
        }
    }
    for i in 0..n {
        let sc = f[ix(i, m)];
        if sc >= best {
            best = sc;
            bi = i;
            bj = m;
        }
    }
    traceback(&q, &s, &ptr, m + 1, bi, bj)
}

fn traceback(
    q: &[u8],
    s: &[u8],
    ptr: &[u8],
    cols: usize,
    i_end: usize,
    j_end: usize,
) -> (String, String, String) {
    let n = q.len();
    let m = s.len();
    let ix = |i: usize, j: usize| i * cols + j;
    let mut i = i_end;
    let mut j = j_end;
    let mut qa = Vec::new();
    let mut sa = Vec::new();
    while i > 0 && j > 0 {
        let p = ptr[ix(i, j)];
        if p == 0x03 {
            break;
        }
        if p == 0x00 {
            qa.push(q[i - 1]);
            sa.push(s[j - 1]);
            i -= 1;
            j -= 1;
        } else if p == 0x01 {
            qa.push(q[i - 1]);
            sa.push(b'-');
            i -= 1;
        } else {
            qa.push(b'-');
            sa.push(s[j - 1]);
            j -= 1;
        }
    }
    qa.reverse();
    sa.reverse();
    let qleft = if i == 0 { &q[..0] } else { &q[..i] };
    let sleft = if j == 0 { &s[..0] } else { &s[..j] };
    let qright = if i_end >= n { &q[..0] } else { &q[i_end..] };
    let sright = if j_end >= m { &s[..0] } else { &s[j_end..] };

    let mut qstr = Vec::new();
    qstr.extend(std::iter::repeat(b'-').take(sleft.len()));
    qstr.extend_from_slice(qleft);
    qstr.extend_from_slice(&qa);
    qstr.extend_from_slice(qright);
    qstr.extend(std::iter::repeat(b'-').take(sright.len()));

    let mut sstr = Vec::new();
    sstr.extend_from_slice(sleft);
    sstr.extend(std::iter::repeat(b'-').take(qleft.len()));
    sstr.extend_from_slice(&sa);
    sstr.extend(std::iter::repeat(b'-').take(qright.len()));
    sstr.extend_from_slice(sright);

    let mid = match_line(&qstr, &sstr);
    (
        String::from_utf8(qstr).unwrap(),
        String::from_utf8(sstr).unwrap(),
        String::from_utf8(mid).unwrap(),
    )
}

/// Keep query bases in `[start, stop]` (1-based inclusive); others become gaps.
pub fn project_query_span(query_aln: &str, start: i32, stop: i32) -> String {
    let bytes = query_aln.as_bytes();
    let mut buf = Vec::with_capacity(bytes.len());
    let mut qpos: i32 = 0;
    for &c in bytes {
        if c == b'-' {
            buf.push(b'-');
        } else {
            qpos += 1;
            buf.push(if qpos >= start && qpos <= stop { c } else { b'-' });
        }
    }
    String::from_utf8(buf).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlap_keeps_full_sequences() {
        let (oq, os, _) = overlap_align("ACGTAAAA", "TTACGT");
        assert_eq!(oq.replace('-', ""), "ACGTAAAA");
        assert_eq!(os.replace('-', ""), "TTACGT");
        assert_eq!(oq.len(), os.len());
    }

    #[test]
    fn project_clip() {
        let p = project_query_span("ACGTAAAA", 1, 4);
        assert_eq!(p, "ACGT----");
    }
}
