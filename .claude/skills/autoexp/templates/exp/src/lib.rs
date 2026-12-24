//! 這次執行共用的讀檔、評分、檢定。每個步驟一個 src/bin/<步驟>.rs。
use std::{fs, io, path::Path};

/// 一個評估單位的結果；gate 用它算分數、配對差值與 p 值。
pub struct Row {
    /// 評估單位，例如 `210001.r0`；不同做法要用同樣的名稱
    pub unit: String,
    /// 獨立單位，例如同一棵樹的多次重抽都寫 `210001`
    pub group: String,
    /// 主指標：這個單位整個答對了嗎
    pub ok: bool,
    /// 中間量：連續、每個單位都算得出來（`gate mid` 登記的那一個）
    pub mid: f64,
    /// 能支持正解的證據有幾筆
    pub evidence: u64,
    /// 那些證據最後被放到哪裡（答錯而且 evidence > 0 時必填）
    pub place: String,
}

pub fn trace(rows: &[Row]) -> String {
    let mut s = String::from("unit\tgroup\toutcome\tmid\tevidence\twhere\n");
    for r in rows {
        s += &format!("{}\t{}\t{}\t{}\t{}\t{}\n", r.unit, r.group, if r.ok { "ok" } else { "wrong" }, r.mid, r.evidence, r.place);
    }
    s
}

pub fn write_trace(path: impl AsRef<Path>, rows: &[Row]) -> io::Result<()> {
    fs::write(path, trace(rows))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trace_format() {
        let r = Row { unit: "t1.r0".into(), group: "t1".into(), ok: false, mid: -1.5, evidence: 2, place: "混雜群".into() };
        assert_eq!(trace(&[r]), "unit\tgroup\toutcome\tmid\tevidence\twhere\nt1.r0\tt1\twrong\t-1.5\t2\t混雜群\n");
    }
}
