//! The update plan: what `gsq engine-export` derives from verified certificates (format
//! "gl1seq-plan/1"): sequences in assembly order with old and new lengths, and for each changed
//! sequence its copied pieces, zones (DESIGN §2.1), moved ranges and changed output intervals.

use crate::intervals::{Iv, IvSet, PieceMap};
use crate::json::J;
use crate::util::{read_all, Result};
use std::collections::HashMap;

#[derive(Clone)]
pub struct SeqPlan {
    pub name: String,
    pub old_len: u64,
    pub new_len: u64,
    pub changed: bool,
    pub pieces: PieceMap,
    pub old_zones: IvSet,
    pub new_zones: IvSet,
    pub moved_old: IvSet,
    pub moved_new: IvSet,
    /// output intervals that are not copies (letters) and, as empty intervals, seams of pieces that
    /// do not continue the input (pipeline.changed_output_intervals)
    pub changed_output: Vec<Iv>,
    /// input intervals not copied in place (for the region re-mapping competitor)
    pub changed_old: Vec<Iv>,
    pub coordinate_preserving: bool,
    pub order_preserving: bool,
}

impl SeqPlan {
    /// The offset (new - old) of the unique piece containing old [a, b); 0 for unchanged sequences.
    #[inline]
    pub fn shift(&self, a: u64, b: u64) -> Option<i64> {
        if !self.changed {
            return Some(0);
        }
        self.pieces.shift(a, b)
    }
}

pub struct Plan {
    pub k: usize,
    pub w: usize,
    pub window: u64,
    pub pad: u64,
    pub seqs: Vec<SeqPlan>,
    pub index: HashMap<String, usize>,
    pub coordinate_preserving: bool,
    pub order_preserving: bool,
    pub sha256: String,
    pub json: J,
}

fn ivs(j: Option<&J>) -> Result<Vec<Iv>> {
    let mut out = Vec::new();
    if let Some(a) = j {
        for x in a.as_arr()? {
            let p = x.as_arr()?;
            ensure!(p.len() == 2, "an interval is not [start, end]");
            let (s, e) = (p[0].as_u64()?, p[1].as_u64()?);
            ensure!(e >= s, "an interval ends before it starts");
            out.push((s, e));
        }
    }
    Ok(out)
}

impl Plan {
    pub fn load(path: &str) -> Result<Plan> {
        let raw = read_all(path)?;
        let sha = crate::util::to_hex(&crate::hash::sha256(&raw));
        let j = J::parse(&raw).map_err(|e| crate::util::Error::new(format!("{}: {}", path, e.msg)))?;
        ensure!(j.get("format").and_then(|x| x.as_str().ok()) == Some("gl1seq-plan/1"), "{} is not a gl1seq-plan/1 file", path);
        let k = j.req("k")?.as_u64()? as usize;
        let w = j.req("w")?.as_u64()? as usize;
        let window = j.req("window")?.as_u64()?;
        let pad = j.req("pad")?.as_u64()?;
        let mut seqs = Vec::new();
        let mut index = HashMap::new();
        for s in j.req("sequences")?.as_arr()? {
            let name = s.req("name")?.as_str()?.to_string();
            let old_len = s.req("old_len")?.as_u64()?;
            let new_len = s.req("new_len")?.as_u64()?;
            let changed = s.req("changed")?.as_bool()?;
            let pieces = if changed {
                let mut v = Vec::new();
                for p in s.req("pieces")?.as_arr()? {
                    let q = p.as_arr()?;
                    ensure!(q.len() == 3, "a piece is not [o0, o1, s]");
                    let (o0, o1, st) = (q[0].as_u64()?, q[1].as_u64()?, q[2].as_u64()?);
                    ensure!(o1 > o0 && o1 <= new_len && st + (o1 - o0) <= old_len, "piece [{}, {}, {}] of {} is out of range", o0, o1, st, name);
                    v.push((o0, o1, st));
                }
                PieceMap::new(&v)
            } else {
                ensure!(old_len == new_len, "{} is unchanged but its lengths differ", name);
                PieceMap::identity(old_len)
            };
            let sp = SeqPlan {
                name: name.clone(),
                old_len,
                new_len,
                changed,
                pieces,
                old_zones: IvSet::new(ivs(s.get("old_zones"))?),
                new_zones: IvSet::new(ivs(s.get("new_zones"))?),
                moved_old: IvSet::new(ivs(s.get("moved_old"))?),
                moved_new: IvSet::new(ivs(s.get("moved_new"))?),
                changed_output: ivs(s.get("changed_output"))?,
                changed_old: ivs(s.get("changed_old"))?,
                coordinate_preserving: s.get("coordinate_preserving").map(|x| x.as_bool()).transpose()?.unwrap_or(!changed),
                order_preserving: s.get("order_preserving").map(|x| x.as_bool()).transpose()?.unwrap_or(true),
            };
            ensure!(index.insert(name.clone(), seqs.len()).is_none(), "{} appears twice in the plan", name);
            seqs.push(sp);
        }
        let coordinate_preserving = seqs.iter().all(|s| s.coordinate_preserving);
        let order_preserving = seqs.iter().all(|s| s.order_preserving);
        if let Some(x) = j.get("coordinate_preserving") {
            ensure!(x.as_bool()? == coordinate_preserving, "the plan's coordinate_preserving disagrees with its sequences");
        }
        Ok(Plan { k, w, window, pad, seqs, index, coordinate_preserving, order_preserving, sha256: sha, json: j })
    }

    pub fn seq(&self, name: &str) -> Option<&SeqPlan> {
        self.index.get(name).map(|&i| &self.seqs[i])
    }
}
