//! Five-part partitions beyond the tetrahedral cone threshold
//! Integer bounds for pairs of endpoints. See LIMIT.md for the run commands.
//! Lengths have scale S. The constants R, D, B and L have scale S squared.

type Z = i64;
const S: Z = 1_000_000;
const R: Z = 317340 * S;
const D: Z = 182660 * S;
const B: Z = 534884 * S;
const L: Z = 212202 * S;

fn sq(x: Z) -> Z {
    x * x
}
fn rt(x: Z) -> Z {
    x.max(0).isqrt()
}
fn rup(x: Z) -> Z {
    rt(x) + 1
}

fn cmax(d: Z, c: Z) -> Z {
    if d >= 2 * c {
        (sq((d + c).max(0)) + 2) / 3
    } else {
        (sq(d) + 1) / 2 + sq(c)
    }
}

// Off-axis includes the case of matching axes with equal coordinate signs.
// Only the last two cases require both secondary axes to be controlled.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Case {
    PositiveOff,
    PositiveControlled,
    MixedOff,
    NegativeOff,
    NegativeCommon,
    Opposite,
    Rows,
}
use Case::*;

#[derive(Debug, Copy, Clone)]
struct Reg {
    lo: [Z; 3],
    hi: [Z; 3],
    h: Z,
    up: Z,
    negative: bool,
    active: bool,
}

impl Reg {
    fn root(negative: bool) -> Self {
        Reg {
            lo: [0; 3],
            hi: [563330, 325740, 325740],
            h: 45000,
            up: 500000,
            negative,
            active: false,
        }
    }

    // Returns false only if the region can be discarded.
    fn trim(&mut self, case: Case) -> bool {
        self.lo[1] = self.lo[1].max(self.lo[2]);
        self.lo[0] = self.lo[0].max(self.lo[1]);
        self.hi[1] = self.hi[1].min(self.hi[0]);
        let third = matches!(case, Opposite | Rows);
        if third {
            self.hi[0] = self.hi[0].min(651463 - self.lo[1]);
            self.hi[1] = self.hi[1].min(651463 - self.lo[0]);
        }
        self.hi[2] = self.hi[2].min(self.hi[1]);
        let [a, b, c] = self.lo;
        let [aa, bb, cc] = self.hi;
        if a > aa || b > bb || c > cc {
            return false;
        }

        let v = sq(a) + sq(b) + sq(c);
        let w = sq(aa) + sq(bb) + sq(cc);
        let m = (if self.negative { (sq((aa - b - c).max(0)) + 2) / 3 } else { cmax(aa - b, cc) })
            .min(L / 2);
        let q = (v - m).max(sq(a + b) / 2 + sq((a - bb - 2 * cc).max(0)) / 6);
        if v > R || q > L {
            return false;
        }

        let mut h =
            self.h.max(rt(105138 * S - m)).max(rt(S * S + R - w - 2 * 563330 * rup(S * S - q)));
        if rup(m) <= 149360 {
            h = h.max(365320 - (519000 * rup(m) + S - 1) / S);
        }
        if self.negative && aa < b + c {
            h = h.max(432660.min(365320 + 299600 * (b + c - aa) / S));
        }
        if case == Rows && !self.negative && a - bb >= 2 * cc {
            h = h.max(100 * b / 107);
        }
        let anchor = if case == PositiveControlled { a } else { b };
        let f = self.up.min(rup(R - v)).min((B - anchor * S + 379999) / 380000);
        if h > f {
            return false;
        }

        // The original witness retains a controlled secondary axis here.
        if third && !self.negative && c > 90000 {
            for t in [40000, 80000, 120000, 160000, 200000, 240000] {
                let rem = sq((D - 534884 * t) / 563330) - cmax(aa - b, cc - t);
                if rem > 0 {
                    h = h.max(38 * t / 100 + rt(rem));
                }
            }
        }
        // An additional witness is available under different hypotheses.
        self.active =
            (f < 200000 && bb - c < 26000) || (f < 340000 && bb - c < 10000) || bb - c < 2000;
        let extra = match case {
            PositiveOff | PositiveControlled => self.active && c > 190000,
            _ => !self.negative && c > 270000 && f < 160000,
        };
        if extra {
            // At least one of the two secondary axes is controlled.
            let mut vals = [0; 2];
            for (j, (low, high, d)) in [(b, bb, aa - c), (c, cc, aa - b)].into_iter().enumerate() {
                let mut mx = h;
                for z in [0, 20000, 50000, 90000, 130000, 180000] {
                    let u = (low - z).max(0);
                    let rem = sq((D - 534884 * u) / 563330) - sq(high - u) - (sq(d) + 1) / 2;
                    if rem > 0 {
                        mx = mx.max(380000 * u / S + rt(rem));
                    }
                }
                vals[j] = mx;
            }
            h = h.max(vals[0].min(vals[1]));
        }
        if h > f {
            return false;
        }
        self.h = h;
        self.up = f;
        true
    }

    fn size(self) -> (Z, usize) {
        (0..3).map(|i| ((self.hi[i] - self.lo[i]) * [3, 2, 2][i], i)).max().unwrap()
    }
}

fn mirror(x: Reg, y: Reg) -> bool {
    let [i, j, k] = y.lo;
    sq(100 * x.lo[0] + 38 * x.h + 50 * i + 19 * y.h)
        <= 2861 * (2 * R + 2 * S * S - sq(i) - sq(j) - sq(k) - sq(y.h))
}

// An upper bound on the negative horizontal dot product is q.
// The last three common-axis tests also use the reflected support points.
fn feasible(x: Reg, y: Reg, case: Case) -> bool {
    let [a, b, c] = x.hi;
    let [i, j, k] = y.hi;
    let q = match case {
        PositiveOff | NegativeOff => a * j + b * i - x.lo[2] * y.lo[2],
        PositiveControlled | NegativeCommon => a * i + b * j - x.lo[2] * y.lo[2],
        MixedOff => a * j + b * i + c * k,
        Opposite | Rows => a * i + b * j + c * k,
    };
    if q < D + x.h * y.h {
        return false;
    }
    let mut f = (x.up - y.h).max(y.up - x.h);
    if matches!(case, NegativeCommon | Opposite | Rows) {
        let sum = (x.lo[0] + y.lo[0]) * S;
        if sum > S * S || sum + 380000 * (x.h + y.h) > 2 * B {
            return false;
        }
        let lim = (2 * B - sum + 379999) / 380000;
        f = f.min(lim - 2 * x.h.min(y.h));
        if !mirror(x, y) || !mirror(y, x) {
            return false;
        }
    }
    sq(a) + sq(b) + sq(c) + sq(i) + sq(j) + sq(k) + 2 * q + sq(f) >= S * S
}

// Opposite and Rows use the same lower bound for the height difference.
// Only their final predicates require the positive endpoint to come first.
fn visit(mut x: Reg, mut y: Reg, case: Case, n: &mut u64) -> bool {
    *n += 1;
    if case == Rows {
        assert!(*n < 40_000_000);
    }
    if matches!(case, Opposite | Rows) {
        let [a, b, c] = x.hi;
        let [i, j, k] = y.hi;
        let gap = rt(S * S - sq(a + i) - sq(b + j) - sq(c + k));
        if x.up - y.h < gap {
            y.h = y.h.max(gap + x.h);
        }
        if y.up - x.h < gap {
            x.h = x.h.max(gap + y.h);
        }
        if x.h > x.up || y.h > y.up {
            return true;
        }
        let (xp, yn) = if x.negative { (y, x) } else { (x, y) };

        let done = match case {
            Opposite => opposite::settled(xp, yn),
            Rows => rows::settled(xp, yn),
            _ => unreachable!(),
        };
        if done {
            return true;
        }
    }
    if !feasible(x, y, case) {
        return true;
    }
    if case == PositiveControlled && positive::good(x, y) {
        return true;
    }
    let (x, y) = if x.size() >= y.size() { (x, y) } else { (y, x) };
    let (_, axis) = x.size();
    if x.hi[axis] - x.lo[axis] <= 1 {
        println!("Undecided pair {:?} {:?}", x, y);
        return false;
    }
    let mut left = x;
    let mut right = x;
    left.hi[axis] = (x.lo[axis] + x.hi[axis]) / 2;
    right.lo[axis] = left.hi[axis];
    (!left.trim(case) || visit(left, y, case, n)) && (!right.trim(case) || visit(right, y, case, n))
}

fn check(case: Case, label: &str) {
    let mut x = Reg::root(matches!(case, NegativeOff | NegativeCommon));
    let mut y = Reg::root(!matches!(case, PositiveOff | PositiveControlled));
    assert!(x.trim(case) && y.trim(case));
    let mut n = 0;
    assert!(visit(x, y, case, &mut n));
    println!("{label} {n}");
}

mod positive {
    use super::*;

    // Bound a signed projection of the chosen witness by testing positive multipliers.
    fn l1(x: Reg, alt: bool, cut: Z) -> bool {
        let [a, b, c] = x.lo;
        let [aa, bb, cc] = x.hi;
        let (e, ee, f, ff) = if alt { (c, cc, b, bb) } else { (b, bb, c, cc) };
        for t in [70000, 100000, 120000, 140000, 150000] {
            let w = (sq(a - ee - 2 * t).max(sq(aa - e - 2 * t)) + 1) / 2
                + sq(f - t).max(sq(ff - t))
                + sq(x.up - t).max(sq(x.h - t));
            if t * cut + 563330 * rup(w) < D {
                return true;
            }
        }
        false
    }

    pub(super) fn good(x: Reg, y: Reg) -> bool {
        let both = |z: Reg| {
            let [a, b, c] = z.lo;
            let delta = R - sq(a) - sq(b) - sq(c) - sq(z.h);
            a > z.hi[1]
                && c > 0
                && z.hi[1] < 300000
                && a + b + c + z.h > S
                && l1(z, false, 1050000)
                && z.h * S + 299600 * (a + b + c) > 2 * D + 49000 * S + delta
                && z.hi[0] + z.hi[1] < 710000
                && z.hi[0] + z.hi[1] + z.hi[2] < 860000
                && z.up < 350000
                && a + b + c > 140000
        };
        let either = |z: Reg| z.active && l1(z, true, 1040000);
        both(x) && both(y) && (either(x) || either(y))
    }

    pub fn run() {
        check(PositiveOff, "positive off");
        check(PositiveControlled, "positive controlled");
    }
}

mod signs {
    use super::*;

    pub fn run() {
        check(MixedOff, "signs mixed off");
        check(NegativeOff, "signs negative off");
        check(NegativeCommon, "signs negative common");
    }
}

mod opposite {
    use super::*;

    // Linear inequalities for one mixed pair.
    pub(super) fn settled(x: Reg, y: Reg) -> bool {
        let [a, b, c] = x.lo;
        let [i, j, k] = y.lo;
        let t = 307 * a + 76 * c + 120 * x.h + 581 * i + 51 * k + 269 * y.h;
        let p = 693 * a + 224 * c + 205 * x.h + 188 * i + 30 * k + 152 * y.h > 500200 * S / 1000;
        let q = 906 * i + 68 * k + 415 * y.h > 499500 * S / 1000;
        let u = t - 54 * x.hi[1] + 140 * j > 501 * S;
        let v = t + 54 * b - 140 * y.hi[1] > 499 * S;
        (x.hi[0] < i || (p && (q || u))) && (y.hi[0] < a || (q && (p || v)))
    }

    pub fn run() {
        check(Opposite, "opposite");
    }
}

mod rows {
    use super::*;

    // The six entries have scale 1000. The projection test uses the last one.
    const TABLE: [[Z; 6]; 15] = [
        [1070, 306, 450, 27, -39, 820],
        [1140, 350, 450, 37, -38, 1300],
        [1200, 375, 450, 44, -25, 1350],
        [1250, 390, 452, 50, -15, 1370],
        [1300, 405, 455, 53, -8, 1350],
        [1350, 413, 455, 59, 2, 1375],
        [1400, 421, 462, 62, 0, 1325],
        [1440, 431, 466, 62, 1, 1300],
        [1470, 439, 470, 57, -2, 1225],
        [1500, 445, 473, 55, -2, 1175],
        [1530, 451, 477, 52, -5, 1125],
        [1560, 459, 480, 48, -7, 1075],
        [1600, 467, 483, 45, -5, 1050],
        [1650, 475, 490, 44, -12, 925],
        [1700, 485, 495, 41, -14, 700],
    ];

    pub(super) fn settled(x: Reg, y: Reg) -> bool {
        let [a, b, c] = x.lo;
        let [aa, bb, cc] = x.hi;
        let [i, j, k] = y.lo;
        let h = x.h;
        if 9 * a + 14 * h < 5 * S || 9 * aa - 14 * h > 5 * S {
            return false;
        }
        if bb <= h {
            return true;
        }
        // The case b <= h is already covered.
        let hmax = x.up.min(bb);
        let dx = R - sq(a) - sq(b) - sq(c) - sq(h);
        let m = 10 * i * S - 9 * (R - sq(i) - sq(j) - sq(k) - sq(y.h));
        if m >= 4950000 * S && 10 * bb <= 17 * h {
            return true;
        }
        if m >= 5300000 * S && bb <= 2 * h {
            return true;
        }
        for [t, l, u, e, d, _] in TABLE {
            if 1000 * bb > t * h && a - bb < 2 * cc {
                continue;
            }
            if m < 10 * l * 1000 * S && ((100 * a < 165 * hmax) || aa * l + hmax * e >= 182660000) {
                continue;
            }
            // After moving the slack to the left, the derivative in h is positive.
            if e + d < 0 || 2000 * (a * u - h * d) > 2 * D + dx {
                return true;
            }
        }
        false
    }

    pub fn run() {
        check(Rows, "rows");
    }
}

mod products {
    use super::*;

    const H: Z = 45000;
    const P: Z = 380000;

    #[derive(Clone, Copy, Debug)]
    struct Cell {
        l: [Z; 3],
        u: [Z; 3],
        s: Z,
        h: Z,
        delta: Z,
    }

    impl Cell {
        fn new(s: Z) -> Self {
            Self { l: [0; 3], u: [570000, 336000, 336000], s, h: 0, delta: 0 }
        }

        fn trim(&mut self) -> bool {
            for j in (0..2).rev() {
                self.l[j] = self.l[j].max(self.l[j + 1]);
            }
            for j in 1..3 {
                self.u[j] = self.u[j].min(self.u[j - 1]);
            }
            if (0..3).any(|j| self.l[j] > self.u[j]) {
                return false;
            }
            let [a, b, c] = self.l;
            let [aa, bb, cc] = self.u;
            let v = sq(a) + sq(b) + sq(c);
            if v > R {
                return false;
            }

            let m = if self.s > 0 {
                if aa - b >= 2 * cc {
                    (sq(aa - b + cc) + 2) / 3
                } else {
                    (sq(aa - b) + 1) / 2 + sq(cc)
                }
            } else {
                (sq((aa - b - c).max(0)) + 2) / 3
            };
            let m = m.min(106101 * S);
            let q = (v - m)
                .max(sq(a + b) / 2 + if self.s > 0 { sq((a - bb - 2 * cc).max(0)) / 6 } else { 0 });
            if q > L {
                return false;
            }

            let mut h = H.max(rt(105138 * S - m));
            let w = sq(aa) + sq(bb) + sq(cc);
            h = h.max(rt(S * S + R - w - 1126660 * (rt(S * S - q) + 1)));
            if self.s > 0 {
                for tt in [80000, 150000, 200000, 250000, 280000, 300000, 310000, 320000, 330000] {
                    let th = (D - B / S * tt) / 563330;
                    let j = (sq(aa - b) + 1) / 2 + sq((cc - tt).max(tt - c));
                    if th > 0 && sq(th) > j {
                        h = h.max(P * tt / S + rt(sq(th) - j));
                    }
                }
                if a - bb >= 2 * cc {
                    h = h.max(rt(sq(b) - 963 * S));
                    h = h.max(1000 * b / 1070);
                    h = h.max(66000.min(1000 * b / 1040));
                    if aa - b + cc <= 556400 {
                        h = h.max(55000);
                    }
                    if aa - b + cc <= 558400 {
                        h = h.max(50000);
                    }
                }
            }

            let j = rt(m) + 1;
            if j <= 149367 {
                h = h.max(365320 - (519000 * j + S - 1) / S);
            }
            if self.s < 0 && b + c > aa {
                h = h.max((750000 - R / S).min(2 * D / S + 299644 * (b + c - aa) / S));
            }
            if sq(h) > R - v || b * S + P * h > B {
                return false;
            }
            self.h = h;
            self.delta = R - v - sq(h);
            true
        }
    }

    fn settled(x: Cell, y: Cell) -> bool {
        let [a, b, c] = x.u;
        let [v, w, z] = y.u;
        let h = x.h * y.h;
        let t = if x.s * y.s > 0 { b * w - x.l[2] * y.l[2] } else { b * w + c * z };
        let sx = sq(x.l[0]) + sq(x.l[1]) + sq(x.l[2]);
        let sy = sq(y.l[0]) + sq(y.l[1]) + sq(y.l[2]);
        let ux = sq(a) + sq(b) + sq(c);
        let uy = sq(v) + sq(w) + sq(z);
        let dist = sq((rt(R - sx) + 1 - y.h).max(rt(R - sy) + 1 - x.h));
        let d = D.max((S * S - ux - uy - dist) / 2 - h);
        let f = a * v + t - h;
        let eps = [
            (0, 380000, 17000, 34500),
            (380000, 428000, 18000, 42000),
            (428000, 456000, 16000, 37000),
            (456000, 484000, 16000, 26500),
            (484000, 530000, 14500, 16000),
            (530000, 600000, 10800, 10800),
        ];
        // Test both orders, taking the first endpoint positive.
        let fail = |z: Cell, w: Cell| {
            if z.s < 0 {
                return false;
            }
            let mut k: Z = 0;
            let mut l: Z = 0;
            if z.u[2] * 5 >= 4 * z.h && z.l[1] - z.u[2] <= 40000 {
                k = if w.s > 0 { 0 } else { 999999 };
                l = k;
                for (lo, hi, u, v) in eps {
                    if z.u[0] >= lo && z.l[0] <= hi {
                        if w.s > 0 {
                            k = k.max(u);
                            l = l.max(v);
                        } else {
                            k = k.min(u);
                            l = l.min(v);
                        }
                    }
                }
                let height = rt(R - sq(z.l[0]) - sq(z.l[1]) - sq(z.l[2])) + 1;
                if w.s < 0 && (z.l[2] * 5 < 4 * height || z.u[1] - z.l[2] > 40000) {
                    k = 0;
                    l = 0;
                }
            }

            // Upper bounds for the same-side and cross-side corrections.
            let mut ep = if w.s > 0 { l } else { -k };
            let mut ec = if w.s > 0 { k } else { -l };
            if w.s < 0 {
                if w.l[0] >= 394000 {
                    ep -= 32500 * (S - k) / S;
                }
                if w.u[0] >= 394000 {
                    ec += (32500 * (S + l) + S - 1) / S;
                }
            }

            // Necessary conditions if a same-side unit pair violates the lower bound.
            let q = h - t;
            let p = Z::try_from(x.delta as i128 * y.delta as i128 / (4 * D) as i128).unwrap() + 1;
            let dv = (x.delta + y.delta + 1) / 2;
            if f >= d
                && q <= p + ep * (D / S) + ep.max(0) * ((dv + p + S - 1) / S)
                && x.l[0] * y.l[0] <= ((D + dv + p + S - 1) / S) * (S + ep)
            {
                return true;
            }

            // Necessary conditions if a cross-side pair violates the upper bound.
            let cut = (D / S) * (S - ec);
            if a * v >= cut && x.l[0] * y.l[0] <= D + dv - q {
                let ad = (a * v / (S - ec) + 1) * S - D;
                let maxdel = dv.min(ad);
                let nt = (2 * R - ux - uy - 2 * maxdel).max(0);
                let eh = |h: Z| h * rt(nt - sq(h));
                let qq = q.max(eh(x.h).min(eh(y.h)) - t);
                if qq <= ec * (D / S) + ec.max(0) * ((maxdel + S - 1) / S) {
                    return true;
                }
            }
            false
        };
        !fail(x, y) && !fail(y, x)
    }

    fn count(x: Cell, y: Cell) -> u64 {
        if settled(x, y) {
            return 1;
        }
        let width = |q: Cell, i: usize| (q.u[i] - q.l[i]) * [3, 2, 2][i];
        let axis = |q: Cell| (0..3).max_by_key(|&i| width(q, i)).unwrap();
        let (mut u, v) = if width(y, axis(y)) > width(x, axis(x)) { (y, x) } else { (x, y) };
        let i = axis(u);
        assert!(u.u[i] - u.l[i] > 1, "inconclusive {:?} {:?}", u, v);
        let mut b = u;
        b.l[i] = (u.l[i] + u.u[i]) / 2;
        u.u[i] = b.l[i];
        let mut n = 1;
        if u.trim() {
            n += count(u, v)
        }
        if b.trim() {
            n += count(b, v)
        }
        n
    }

    pub fn run() {
        for (s, t) in [(1, 1), (1, -1)] {
            let (mut x, mut y) = (Cell::new(s), Cell::new(t));
            assert!(x.trim() && y.trim());
            let n = count(x, y);
            println!("products {s} {t} {n}");
        }
    }
}

fn main() {
    positive::run();
    signs::run();
    products::run();
    opposite::run();
    rows::run();
    println!("PASS");
}
