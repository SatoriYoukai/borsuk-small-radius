// Tetrahedral fans and five-part Borsuk partitions in four dimensions.
// rustc --edition=2021 -O -C overflow-checks=yes verify.rs
// Integer units are 1/S for lengths and 1/S^2 for squared lengths.
type Int = i128;

const S: Int = 1_000_000;
const R: Int = 316_300 * S; // r (the square of the enclosing radius)
const LOSS: Int = 100 * S; // eta
const D: Int = S * S / 2 - LOSS - R;
const P: Int = 390_000;
const T: Int = 200_000;
const CUT: Int = 258_000;

const fn sq(x: Int) -> Int {
    x * x
}
// Ceiling for n >= 0, k > 0.
const fn up(n: Int, k: Int) -> Int {
    (n + k - 1) / k
}

// One-sided bounds, rounded once. isqrt is the floor square root.
const B: Int = (sq(S) + sq(P)).isqrt() / 2 + 1; // upper
const BASE: Int = sq(D) / R; // lower for d^2/r
const L: Int = R - BASE; // upper for r-d^2/r
const W: Int = R - sq(S) / 4;
const SLOPE: Int = (4 * W).isqrt() + 1; // upper for 2 sqrt(w)
const NEG: Int = (4 * W / 3).isqrt(); // lower for 2 sqrt(w/3)
const NEIGHBOUR: Int = sq(D - T * B) / R; // lower for (d-tB)^2/r

#[derive(Clone, Copy, Debug)]
struct Region {
    sign: Int,
    lo: [Int; 3],
    hi: [Int; 3],
}

#[derive(Clone, Copy, Debug)]
struct PointBounds {
    region: Region,
    height: Int,  // lower
    deficit: Int, // upper
}

fn initial(sign: Int) -> Region {
    let a = R.isqrt() + 1;
    let b = (L / 2).isqrt() + 1;
    Region {
        sign,
        lo: [0; 3],
        hi: [a, b, b],
    }
}

// Return the upper rounding of m, with u = a - b.
fn projection(sign: Int, u: Int, c: Int) -> Int {
    if sign < 0 {
        up(sq((u - c).max(0)), 3)
    } else if u >= 2 * c {
        up(sq(u + c), 3)
    } else {
        up(sq(u), 2) + sq(c)
    }
}

fn bounds(mut x: Region) -> Option<PointBounds> {
    // Intersect with a >= b >= c and replace by a containing box.
    x.lo[1] = x.lo[1].max(x.lo[2]);
    x.lo[0] = x.lo[0].max(x.lo[1]);
    x.hi[1] = x.hi[1].min(x.hi[0]);
    x.hi[2] = x.hi[2].min(x.hi[1]);
    if (0..3).any(|i| x.lo[i] > x.hi[i]) {
        return None;
    }
    let [a, b, c] = x.lo;
    let [aa, bb, cc] = x.hi;
    let norm2 = sq(a) + sq(b) + sq(c);
    if norm2 > R {
        return None;
    }

    // Lower q at the monotone corner. Our upper bound on m below uses a different corner.
    let q = if x.sign > 0 {
        sq(a + b) / 2 + sq((a - b - 2 * cc).max(0)) / 6
    } else {
        norm2 - projection(-1, a - b, c)
    };
    if q > L {
        return None;
    }
    let m = projection(x.sign, aa - b, if x.sign > 0 { cc } else { c }).min(up(L, 2));
    let mut h = (BASE - m).isqrt();

    // The height restriction on a witness in the same cone.
    if x.sign < 0 && b + c > aa {
        let axial = (S * S - 2 * LOSS - R - S * S / 4) / S;
        let outer = (2 * D + NEG * (b + c - aa)) / S;
        h = h.max(axial.min(outer));
    } else if m * sq(R) <= sq(D) * W {
        h = h.max(2 * D / S - up(SLOPE * (m.isqrt() + 1), S));
    }

    // The middle bound applies independently of which two axes are controlled.
    if x.sign > 0 && c > CUT {
        let j = |v, diff| sq(v - T) + up(sq(diff), 2);
        let mut js = [j(aa, bb - c), j(bb, aa - c), j(cc, aa - b)];
        js.sort_unstable();
        if js[1] < NEIGHBOUR {
            h = h.max(P * T / S + (NEIGHBOUR - js[1]).isqrt());
        }
    }
    let deficit = R - norm2 - sq(h);
    if deficit < 0 {
        return None;
    }
    Some(PointBounds {
        region: x,
        height: h,
        deficit,
    })
}

fn certified(x: PointBounds, y: PointBounds) -> bool {
    let [a, b, c] = x.region.hi;
    let [aa, bb, cc] = y.region.hi;
    let last = if x.region.sign == y.region.sign {
        -x.region.lo[2] * y.region.lo[2]
    } else {
        c * cc
    };
    let product = x.height * y.height;
    let tail = b * bb + last;
    let possible = a * aa + tail >= D + product;
    let controlled = |z: PointBounds| S * z.region.lo[0] + P * z.height <= B * S;

    // The three conclusions of the integer verification lemma in order.
    let different = a * bb + b * aa + last < D + product;
    let axis = !possible || !controlled(x) || !controlled(y);
    let margin =
        (!possible && a * aa < D) || 4 * D * (product - tail - LOSS) > x.deficit * y.deficit;
    different && axis && margin
}

fn check(x: PointBounds, y: PointBounds) -> u64 {
    if certified(x, y) {
        return 1;
    }
    // Split a longest weighted edge of the product of the two boxes.
    let pair = [x, y];
    let width = |k: usize| {
        let region = pair[k / 3].region;
        let i = k % 3;
        (region.hi[i] - region.lo[i]) * [3, 2, 2][i]
    };
    let k = (0..6).max_by_key(|&i| width(i)).unwrap();
    let i = k % 3;
    let mut left = pair[k / 3].region;
    let mut right = left;
    assert!(left.hi[i] - left.lo[i] > 1, "unresolved boxes {pair:?}");
    let mid = (left.hi[i] + left.lo[i]) / 2;
    left.hi[i] = mid;
    right.lo[i] = mid;

    let mut nodes = 1;
    for child in [left, right] {
        if let Some(z) = bounds(child) {
            nodes += check(z, pair[1 - k / 3]);
        }
    }
    nodes
}

fn main() {
    assert!(D > T * B && CUT > T && BASE > up(L, 2));
    assert!(3 * sq(D) > sq(R) && 4 * (R - sq(CUT)) < S * S - 2 * LOSS);
    for (s, t) in [(1, 1), (1, -1), (-1, -1)] {
        let nodes = check(bounds(initial(s)).unwrap(), bounds(initial(t)).unwrap());
        println!("{s:+} {t:+}  {nodes} nodes");
    }
    println!("PASS");
}
