"""Compare the marked shear paths with §1.4 of Ihryun. No geometry or C4."""

from itertools import combinations, pairwise, product


def edges(word):
    return frozenset(tuple(sorted(pair)) for pair in pairwise(map(int, word)))


def double_fans(bit):
    """Open each of two squares at one edge and choose one common hinge."""
    cap = [(u, v) for u, v in CUBE if not (u & bit or v & bit)]
    assert len(cap) == 4
    for omit, other, hinge in product(cap, cap, range(8)):
        if hinge & bit:
            continue
        upper = {e for e in cap if e != omit}
        lower = {(u ^ bit, v ^ bit) for u, v in cap if (u, v) != other}
        yield frozenset(upper | lower | {(hinge, hinge ^ bit)})


def connected(tree):
    reached = {0}
    for _ in range(7):
        for u, v in tree:
            if u in reached or v in reached:
                reached.update((u, v))
    return len(reached) == 8


CUBE = [(u, v) for u, v in combinations(range(8), 2) if u ^ v in (1, 2, 4)]


def main():
    trees = {frozenset(t) for t in combinations(CUBE, 7) if connected(t)}
    assert len(trees) == 384
    fans = [set(double_fans(bit)) for bit in (1, 2, 4)]
    for bit, group in zip((1, 2, 4), fans):
        assert len(group) == 64
        assert group == {t for t in trees if sum(u ^ v == bit for u, v in t) == 1}
    assert len(set.union(*fans)) == 192
    print("family  all  X  Y  Z  outside")
    seen = set()
    for label, word in zip("ABC", ("10457623", "104573", "204673")):
        path = edges(word)
        inverse = {(7 - v, 7 - u) for u, v in path}
        group = set()
        for p in (path, inverse):
            hits = {t for t in trees if p <= t}
            assert hits and hits.isdisjoint(seen)
            seen.update(hits)
            group.update(hits)
        print(label, len(group), *(len(group & f) for f in fans),
              len(group.difference(*fans)))
    assert edges("10457623") in fans[1]
    assert (edges("104573") | edges("23") | edges("67")) in fans[1]


if __name__ == "__main__":
    main()
