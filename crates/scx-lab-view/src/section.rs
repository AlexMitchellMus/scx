// Written for solidcorex. Apache-2.0.
//! The section view (PF10127): a plane through the drawn body, what lies before it hidden and
//! the cut filled. It is made from the display mesh alone, never by a Boolean, so a broken
//! body or a failed operation's inputs are cut as well, and nothing is rebuilt.
//!
//! The cut is made a hair inside the half that is kept ([`Cut::new`]), so a flat face lying in
//! the plane needs no case of its own, and what only touches the plane leaves nothing. A point
//! on the cut counts as cut away, so a closed mesh always gives closed loops. Material is where the loops wind about a point more
//! times forward than back (each triangle is wound outward), so a void, a solid in a void and
//! solids that overlap (a failed Boolean's inputs) all fill right.

use std::collections::HashMap;

use crate::scene::{Scene, along, cross, dot, norm, sub};

/// Which way the plane faces.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Facing {
    /// Square to the x axis.
    #[default]
    X,
    /// Square to the y axis.
    Y,
    /// Square to the z axis.
    Z,
    /// Square to a direction (unit): the camera's when it was chosen, toward the eye.
    View([f64; 3]),
}

impl Facing {
    /// The direction the position is measured along (unit).
    #[must_use]
    pub const fn normal(self) -> [f64; 3] {
        match self {
            Self::X => [1.0, 0.0, 0.0],
            Self::Y => [0.0, 1.0, 0.0],
            Self::Z => [0.0, 0.0, 1.0],
            Self::View(n) => n,
        }
    }
}

/// The section as the user set it, shared by both views and carried in the page's address.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Setting {
    /// Whether the body is cut.
    pub on: bool,
    /// Which way the plane faces.
    pub facing: Facing,
    /// The plane's position along [`Facing::normal`] (mm), as set: it is held within the part
    /// where it is used. `None` until a body is there to put it in the middle of.
    pub at: Option<f64>,
    /// Whether the half below the plane is cut away, not the half above it.
    pub flip: bool,
}

impl Setting {
    /// The setting on a new plane: in the middle of the part, the half on the eye's side
    /// (`toward_eye`, from what is looked at) cut away, so the cut is seen.
    #[must_use]
    pub fn facing(self, facing: Facing, toward_eye: [f64; 3]) -> Self {
        Self {
            facing,
            at: None,
            flip: dot(facing.normal(), toward_eye) < 0.0,
            ..self
        }
    }

    /// The position used on a part reaching over `lo..=hi`: as set, held within it.
    #[must_use]
    pub fn position(&self, [lo, hi]: [f64; 2]) -> f64 {
        self.at
            .map_or_else(|| lo.midpoint(hi), |at| at.max(lo).min(hi))
    }

    /// The address fragment's pairs (`&section-view=x&section-at=2.5&section-flip=1`; the plane
    /// square to a view by its direction, `0.6,0,0.8`), nothing when off. The hyphen keeps them
    /// apart from a case's parameters, whose names are identifiers.
    #[must_use]
    pub fn fragment(&self) -> String {
        if !self.on {
            return String::new();
        }
        let plane = match self.facing {
            Facing::X => "x".to_string(),
            Facing::Y => "y".to_string(),
            Facing::Z => "z".to_string(),
            Facing::View([x, y, z]) => format!("{x},{y},{z}"),
        };
        let at = self
            .at
            .map_or_else(String::new, |at| format!("&section-at={at}"));
        let mut s = format!("&section-view={plane}{at}");
        if self.flip {
            s.push_str("&section-flip=1");
        }
        s
    }

    /// Takes one pair of an address's fragment, if it is the section's.
    pub fn read(&mut self, key: &str, value: &str) {
        match key {
            "section-view" => {
                let facing = match value {
                    "x" => Some(Facing::X),
                    "y" => Some(Facing::Y),
                    "z" => Some(Facing::Z),
                    _ => direction(value).map(Facing::View),
                };
                if let Some(f) = facing {
                    self.on = true;
                    self.facing = f;
                }
            }
            "section-at" => self.at = value.parse().ok().filter(|x: &f64| x.is_finite()),
            "section-flip" => self.flip = value == "1",
            _ => {}
        }
    }

    /// Whether `key` is one of the section's keys in an address.
    #[must_use]
    pub fn is_key(key: &str) -> bool {
        matches!(key, "section-view" | "section-at" | "section-flip")
    }

    /// The setting in words, as a report carries it.
    #[must_use]
    pub fn text(&self) -> String {
        if !self.on {
            return "off".to_string();
        }
        let [x, y, z] = self.facing.normal();
        let at = self
            .at
            .map_or_else(|| "the middle".to_string(), |a| format!("{a} mm"));
        let side = if self.flip { "below" } else { "above" };
        format!("square to ({x}, {y}, {z}) at {at}, {side} it cut away")
    }
}

/// The unit direction written `x,y,z`.
fn direction(text: &str) -> Option<[f64; 3]> {
    let v: Vec<f64> = text
        .split(',')
        .map(str::parse)
        .collect::<Result<_, _>>()
        .ok()?;
    let v: [f64; 3] = v.try_into().ok()?;
    let n = norm(v);
    // one written as a unit vector is taken as it stands, so it is written back the same
    if (n - 1.0).abs() < 1e-12 {
        return Some(v);
    }
    (n.is_finite() && n > 0.0).then(|| v.map(|x| x / n))
}

/// The plane: a point `p` is cut away where `normal . p` is past `offset`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cut {
    /// Toward the half cut away (unit).
    pub normal: [f64; 3],
    /// How far along it that half begins.
    pub offset: f64,
}

impl Cut {
    /// The plane `setting` puts at `at` through a part whose points are at most `far` from the
    /// origin, moved into the half that is kept by what the drawing's single precision tells
    /// apart there.
    #[must_use]
    pub fn new(setting: &Setting, at: f64, far: f64) -> Self {
        let n = setting.facing.normal();
        let on = 4.0 * f64::from(f32::EPSILON) * far;
        if setting.flip {
            Self {
                normal: n.map(|x| -x),
                offset: -at - on,
            }
        } else {
            Self {
                normal: n,
                offset: at - on,
            }
        }
    }

    /// Whether `p` is cut away.
    #[must_use]
    pub const fn removes(&self, p: [f64; 3]) -> bool {
        dot(self.normal, p) >= self.offset
    }

    /// The part of the segment `p`, `q` that is kept, if any.
    #[must_use]
    pub fn keep(&self, p: [f64; 3], q: [f64; 3]) -> Option<[[f64; 3]; 2]> {
        match (self.removes(p), self.removes(q)) {
            (true, true) => None,
            (false, false) => Some([p, q]),
            (gone, _) => {
                let d = |x| dot(self.normal, x) - self.offset;
                let m = crate::display::lerp(p, q, d(p) / (d(p) - d(q)));
                Some(if gone { [m, q] } else { [p, m] })
            }
        }
    }
}

/// A scene's triangles with the points at the same place made one: a mesher may list a point
/// once per face, and the section is followed from triangle to triangle through shared sides.
#[derive(Debug, Default)]
pub struct Skin {
    points: Vec<[f64; 3]>,
    triangles: Vec<[u32; 3]>,
}

impl Skin {
    /// The skin of `scene`.
    #[must_use]
    pub fn of(scene: &Scene) -> Self {
        let mut out = Self::default();
        let mut at: HashMap<[u64; 3], u32> = HashMap::with_capacity(scene.positions.len());
        let one: Vec<u32> = scene
            .positions
            .iter()
            .map(|p| {
                // `+ 0.0` makes -0 and 0 one place
                *at.entry(p.map(|x| (x + 0.0).to_bits())).or_insert_with(|| {
                    out.points.push(*p);
                    (out.points.len() - 1) as u32
                })
            })
            .collect();
        for t in &scene.triangles {
            let [Some(&a), Some(&b), Some(&c)] = t.map(|k| one.get(k as usize)) else {
                continue;
            };
            // one with two corners at a place is a side met twice, from both ways: nothing
            if a != b && b != c && c != a {
                out.triangles.push([a, b, c]);
            }
        }
        out
    }

    /// How far the skin reaches along `n`, lowest and highest; `None` where there is none.
    #[must_use]
    pub fn reach(&self, n: [f64; 3]) -> Option<[f64; 2]> {
        self.points.iter().map(|p| dot(n, *p)).fold(None, |r, d| {
            Some(r.map_or([d, d], |[l, h]: [f64; 2]| [l.min(d), h.max(d)]))
        })
    }

    /// The farthest a point is from the origin.
    #[must_use]
    pub fn far(&self) -> f64 {
        self.points.iter().map(|p| norm(*p)).fold(0.0, f64::max)
    }
}

/// One straight piece of the section's outline in the plane, material on its left.
#[derive(Debug, Clone, Copy)]
struct Side {
    a: [f64; 2],
    b: [f64; 2],
}

impl Side {
    const fn low(&self) -> f64 {
        self.a[1].min(self.b[1])
    }

    const fn high(&self) -> f64 {
        self.a[1].max(self.b[1])
    }

    /// Its place across at height `v`, exact at its ends.
    fn across(&self, v: f64) -> f64 {
        if v == self.a[1] {
            self.a[0]
        } else if v == self.b[1] {
            self.b[0]
        } else {
            let t = (v - self.a[1]) / (self.b[1] - self.a[1]);
            self.a[0] + t * (self.b[0] - self.a[0])
        }
    }

    /// What crossing it from left to right adds to the winding: +1 into material.
    const fn turn(&self) -> i32 {
        if self.b[1] < self.a[1] { 1 } else { -1 }
    }
}

/// How often `sides` wind about `p`, counted across to its left.
fn winding<'a>(sides: impl IntoIterator<Item = &'a Side>, p: [f64; 2]) -> i32 {
    sides
        .into_iter()
        .filter(|s| s.low() <= p[1] && p[1] < s.high() && s.across(p[1]) < p[0])
        .map(Side::turn)
        .sum()
}

/// The section of a skin by a plane.
#[derive(Debug, Clone)]
pub struct Section {
    /// The plane.
    pub cut: Cut,
    /// The outline, each piece's two ends.
    pub outline: Vec<[[f64; 3]; 2]>,
    /// The fill, in triangles that do not overlap.
    pub fill: Vec<[[f64; 3]; 3]>,
    /// Whether the outline has loose ends: the mesh is open there. A loop round a loose end is
    /// not filled, as what it holds is not known.
    pub open: bool,
    /// Whether some closed loop winds about a place backward: the mesh is inside out there. It
    /// is not filled.
    pub inside_out: bool,
    axes: [[f64; 3]; 2],
    sides: Vec<Side>,
}

/// Two unit directions in the plane square to `n`, right-handed with it.
fn axes(n: [f64; 3]) -> [[f64; 3]; 2] {
    let [x, y, z] = n.map(f64::abs);
    let least = if x <= y && x <= z {
        [1.0, 0.0, 0.0]
    } else if y <= z {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let u = cross(least, n);
    let len = norm(u);
    let u = u.map(|c| c / len);
    [u, cross(n, u)]
}

/// The root of `k` in the forest `up`.
fn root(up: &mut [usize], mut k: usize) -> usize {
    while let Some(&p) = up.get(k)
        && p != k
    {
        let g = up.get(p).copied().unwrap_or(p);
        if let Some(x) = up.get_mut(k) {
            *x = g;
        }
        k = g;
    }
    k
}

impl Section {
    /// Cuts `skin` by `cut`.
    #[must_use]
    pub fn of(skin: &Skin, cut: Cut) -> Self {
        let axes = axes(cut.normal);
        let depth: Vec<f64> = skin
            .points
            .iter()
            .map(|p| dot(cut.normal, *p) - cut.offset)
            .collect();
        let far = |k: u32| depth.get(k as usize).copied().unwrap_or(0.0);
        let point = |k: u32| skin.points.get(k as usize).copied().unwrap_or_default();
        // each triangle side the plane crosses is one node of the outline
        let mut nodes: HashMap<(u32, u32), usize> = HashMap::new();
        let mut places: Vec<[f64; 3]> = Vec::new();
        let mut pieces: Vec<[usize; 2]> = Vec::new();
        for &[a, b, c] in &skin.triangles {
            let (mut from, mut to) = (None, None);
            for (p, q) in [(a, b), (b, c), (c, a)] {
                let gone = (far(p) >= 0.0, far(q) >= 0.0);
                if gone.0 == gone.1 {
                    continue;
                }
                // read from the lower point, so both triangles on the side get the same place
                let (l, h) = (p.min(q), p.max(q));
                let k = *nodes.entry((l, h)).or_insert_with(|| {
                    let (dl, dh) = (far(l), far(h));
                    places.push(crate::display::lerp(point(l), point(h), dl / (dl - dh)));
                    places.len() - 1
                });
                // round an outward-wound triangle, the plane is left where its boundary comes
                // back to the kept half: the outline runs from there with material on its left
                if gone.0 {
                    from = Some(k);
                } else {
                    to = Some(k);
                }
            }
            if let (Some(f), Some(t)) = (from, to) {
                pieces.push([f, t]);
            }
        }
        // the outline's connected parts, and those with a loose end
        let mut up: Vec<usize> = (0..places.len()).collect();
        let mut ends = vec![0_i32; places.len()];
        for &[f, t] in &pieces {
            for (k, n) in [(f, 1), (t, -1)] {
                if let Some(e) = ends.get_mut(k) {
                    *e += n;
                }
            }
            let (f, t) = (root(&mut up, f), root(&mut up, t));
            if let Some(x) = up.get_mut(f) {
                *x = t;
            }
        }
        let loose: std::collections::HashSet<usize> = ends
            .iter()
            .enumerate()
            .filter(|(_, n)| **n != 0)
            .map(|(k, _)| root(&mut up, k))
            .collect();
        let place = |k: usize| places.get(k).copied().unwrap_or_default();
        let flat = |p: [f64; 3]| axes.map(|x| dot(x, p));
        let mut closed: std::collections::BTreeMap<usize, Vec<Side>> =
            std::collections::BTreeMap::new();
        let mut open: std::collections::BTreeMap<usize, [f64; 2]> =
            std::collections::BTreeMap::new();
        let mut outline = Vec::with_capacity(pieces.len());
        for &[f, t] in &pieces {
            let part = root(&mut up, f);
            let ends = [place(f), place(t)];
            let [a, b] = ends.map(flat);
            if loose.contains(&part) {
                open.entry(part)
                    .or_insert_with(|| [a[0].midpoint(b[0]), a[1].midpoint(b[1])]);
            } else {
                closed.entry(part).or_default().push(Side { a, b });
            }
            if ends[0] != ends[1] {
                outline.push(ends);
            }
        }
        // a loop round a loose end is not filled
        closed.retain(|_, sides| open.values().all(|p| winding(sides.iter(), *p) == 0));
        let mut sides: Vec<Side> = closed.into_values().flatten().collect();
        sides.retain(|s| s.a[1] != s.b[1]);
        let origin = cut.normal.map(|x| x * cut.offset);
        let [u, v] = axes;
        let lift = |p: [f64; 2]| {
            [
                origin[0] + p[0] * u[0] + p[1] * v[0],
                origin[1] + p[0] * u[1] + p[1] * v[1],
                origin[2] + p[0] * u[2] + p[1] * v[2],
            ]
        };
        let (flat_fill, backward) = fill(&sides);
        Self {
            cut,
            outline,
            fill: flat_fill.into_iter().map(|t| t.map(lift)).collect(),
            open: !open.is_empty(),
            // a void whose own solid is open winds backward alone: that is not inside out
            inside_out: backward && open.is_empty(),
            axes,
            sides,
        }
    }

    /// Where the ray from `origin` along `dir` meets the fill, as a multiple of `dir`.
    #[must_use]
    pub fn hit(&self, origin: [f64; 3], dir: [f64; 3]) -> Option<f64> {
        let s = (self.cut.offset - dot(self.cut.normal, origin)) / dot(self.cut.normal, dir);
        if !s.is_finite() || s <= 0.0 {
            return None;
        }
        let p = along(origin, dir, s);
        (winding(&self.sides, self.axes.map(|x| dot(x, p))) > 0).then_some(s)
    }

    /// The fill's area (mm^2).
    #[must_use]
    pub fn area(&self) -> f64 {
        self.fill
            .iter()
            .map(|[a, b, c]| norm(cross(sub(*b, *a), sub(*c, *a))) / 2.0)
            .sum()
    }
}

/// A stretch of the fill between two sides (indices), open upward from a height.
type Stretch = (usize, usize, f64);

/// The places the sides wind about forward, as triangles, and whether they wind about any
/// place backward. Swept upward from one end to the next: between the same two sides the fill
/// is one trapezium, however many ends lie elsewhere at its heights.
fn fill(sides: &[Side]) -> (Vec<[[f64; 2]; 3]>, bool) {
    let mut heights: Vec<f64> = sides.iter().flat_map(|s| [s.a[1], s.b[1]]).collect();
    heights.sort_by(f64::total_cmp);
    heights.dedup();
    let mut order: Vec<usize> = (0..sides.len()).collect();
    let low = |k: &usize| sides.get(*k).map_or(0.0, Side::low);
    order.sort_by(|a, b| low(a).total_cmp(&low(b)));
    let mut coming = order.into_iter().peekable();
    let mut sweep = Sweep {
        sides,
        across: sides
            .iter()
            .flat_map(|s| [s.a[0].abs(), s.b[0].abs()])
            .fold(0.0, f64::max),
        running: Vec::new(),
        out: Vec::new(),
        backward: false,
    };
    let mut now: Vec<usize> = Vec::new();
    for w in heights.windows(2) {
        let [lo, hi] = *w else { continue };
        now.retain(|k| sides.get(*k).is_some_and(|s| s.high() > lo));
        while let Some(k) = coming.next_if(|k| low(k) <= lo) {
            now.push(k);
        }
        sweep.band(&mut now, lo, hi, 24);
    }
    if let Some(&top) = heights.last() {
        sweep.keep(top, &[]);
    }
    (sweep.out, sweep.backward)
}

/// The state of [`fill`]'s sweep.
struct Sweep<'a> {
    sides: &'a [Side],
    /// The largest place across, the scale two crossing sides are told apart at.
    across: f64,
    running: Vec<Stretch>,
    out: Vec<[[f64; 2]; 3]>,
    backward: bool,
}

impl Sweep<'_> {
    fn at(&self, k: usize, v: f64) -> f64 {
        self.sides.get(k).map_or(0.0, |s| s.across(v))
    }

    /// The band `lo..hi`, crossed whole by the sides `now`; split where two of them cross (the
    /// outlines of overlapping solids), at most `depth` times over.
    fn band(&mut self, now: &mut [usize], lo: f64, hi: f64, depth: u32) {
        let mid = lo.midpoint(hi);
        now.sort_by(|a, b| self.at(*a, mid).total_cmp(&self.at(*b, mid)));
        if depth > 0 && lo < mid && mid < hi {
            let least = 1e-12 * self.across;
            let crossing = now.windows(2).find_map(|w| {
                let [left, right] = *w else { return None };
                let gap = |v| self.at(right, v) - self.at(left, v);
                let (l, h) = (gap(lo), gap(hi));
                let x = lo + (hi - lo) * (l / (l - h));
                (l.min(h) < -least && lo < x && x < hi).then_some(x)
            });
            if let Some(x) = crossing {
                self.band(now, lo, x, depth - 1);
                self.band(now, x, hi, depth - 1);
                return;
            }
        }
        let mut filled = Vec::new();
        let (mut turns, mut left, mut last) = (0, None, 0.0);
        for &k in &*now {
            let x = self.at(k, mid);
            // (two sides at one place come in either order)
            self.backward |= turns < 0 && x - last > 1e-9 * self.across;
            last = x;
            turns += self.sides.get(k).map_or(0, Side::turn);
            match left {
                None if turns > 0 => left = Some(k),
                Some(l) if turns <= 0 => {
                    filled.push((l, k));
                    left = None;
                }
                _ => {}
            }
        }
        self.keep(lo, &filled);
    }

    /// Ends at height `v` the stretches not in `filled`, and starts those of it not running.
    fn keep(&mut self, v: f64, filled: &[(usize, usize)]) {
        let (on, over): (Vec<Stretch>, Vec<Stretch>) = std::mem::take(&mut self.running)
            .into_iter()
            .partition(|(l, r, _)| filled.contains(&(*l, *r)));
        for (l, r, from) in over {
            let [a, b, c, d] = [
                [self.at(l, from), from],
                [self.at(r, from), from],
                [self.at(r, v), v],
                [self.at(l, v), v],
            ];
            for t in [[a, b, c], [a, c, d]] {
                if t[0] != t[1] && t[1] != t[2] && t[2] != t[0] {
                    self.out.push(t);
                }
            }
        }
        self.running = on;
        for &(l, r) in filled {
            if !self.running.iter().any(|s| (s.0, s.1) == (l, r)) {
                self.running.push((l, r, v));
            }
        }
    }
}
