//! 解析 BAM 一行：比對區段與指定位置的鹼基（hgreads、hgdrop 共用）

/// 比對到參考的區段：(參考起點, read 上的起點, 長度)
pub fn blocks(start: i64, cigar: &str) -> (Vec<(i64, usize, i64)>, i64) {
    let (mut q, mut r, mut n, mut o) = (0usize, start, 0i64, vec![]);
    for c in cigar.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as i64;
            continue;
        }
        match c {
            b'M' | b'=' | b'X' => {
                o.push((r, q, n));
                q += n as usize;
                r += n;
            }
            b'I' | b'S' => q += n as usize,
            b'D' | b'N' => r += n,
            _ => {}
        }
        n = 0;
    }
    (o, r)
}

/// 遞增的位置清單在這條 read 上各是什麼鹼基。
pub fn bases<'a>(seq: &'a [u8], b: &'a [(i64, usize, i64)], pos: impl Iterator<Item = i64> + 'a) -> impl Iterator<Item = Option<u8>> + 'a {
    let mut i = 0;
    pos.map(move |p| {
        while i < b.len() && b[i].0 + b[i].2 <= p {
            i += 1;
        }
        (i < b.len() && b[i].0 <= p).then(|| seq[b[i].1 + (p - b[i].0) as usize])
    })
}
