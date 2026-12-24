"""Coordinate regression for steps 4ш and 4щ. Reuses the original unfolding."""

from collections import Counter
from cmath import rect
from math import sin, sqrt

from test_shear_audit import angles, bary, demand, det, root, unfold


def junction(h):
    # At the A root B is negative on the diagonal and positive on the axis.
    def value(r):
        s = root(h, r, 0)
        return angles(s, r * s, h)[1]

    lo, hi = 0., 1.
    demand(value(lo) < 0 < value(hi), h)
    for _ in range(52):
        mid = (lo + hi) / 2
        if value(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def cases():
    for h in (.1, .75, 1., 1.26, 2.5, 8., 64.):
        r = junction(h)
        s = root(h, r, 0)
        yield "junction", h, s, r * s
        for factor in (1.00001, 1.0001):
            yield "after junction", h, factor * s, r * (factor * s)
        for ratio in (1., (1 + r) / 2):
            a, b = (root(h, ratio, i) for i in (0, 1))
            demand(a < b, h, ratio)
            yield "between", h, (a + b) / 2, ratio * ((a + b) / 2)
            yield "B zero", h, b, ratio * b
    for h in (8., 64.):
        for y in (.999999, 1., 1.000001):
            yield "near y=1", h, 3.5 + y, 3.5 - y


def test():
    counts = Counter()
    vector_error = height_error = 0.
    for kind, h, s, v in cases():
        x, y = (s + v) / 2, (s - v) / 2
        a, b, delta, p, hf = angles(s, v, h)
        context = kind, h, x, y, a, b
        if kind == "junction":
            demand(max(abs(a), abs(b)) < 1e-12, context)
        else:
            demand(a < 0, context)
            if kind == "after junction":
                demand(b < 0, context)
            elif kind == "B zero":
                demand(abs(b) < 1e-12, context)
            else:
                demand(b > 0, context)

        for word in ("10457623", "67320154"):
            net = unfold(x, y, h, word)
            start = net[int(word[0])][0]
            tri = net[int(word[-1])]
            end, n, pole = tri
            ds, dn = start - end, n - end
            # SK points right, the first face is above it. Positive angles
            # in the proof are clockwise in this complex coordinate system.
            predicted = dn / abs(dn) * rect(4 * sqrt(2) * sin(delta) * sin(p - delta),
                                            -(2 * delta - p))
            height = abs(det(end - n, pole - n)) / abs(pole - n)
            expected = hf / sqrt(1 + h*h + x*x + y*y + 2*y)
            vector_error = max(vector_error, abs(ds - predicted))
            height_error = max(height_error, abs(height - expected))
            demand(abs(ds - predicted) < 1e-10 and abs(height - expected) < 1e-10,
                   context, word, ds, predicted, height, expected)
            if kind == "junction":
                demand(abs(ds) < 1e-10, context, word, ds)
            else:
                l, r = bary(start, tri)
                demand(min(l, r, 1 - l - r) > 0, context, word, l, r)
                if kind != "after junction":
                    demand(abs(ds) < .5 and height > 1, context, word)
            counts[kind] += 1
    print("PASS", counts, "max errors", vector_error, height_error)


if __name__ == "__main__":
    test()
