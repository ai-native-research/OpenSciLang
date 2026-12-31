"""Iiams et al. (2019), Fig. S3A-B. Exact sample contrasts from plotted dots."""
from fractions import Fraction as F

# Each group pairs native image y centers with nearest counts, ordered WL WS ML MS.
DATA = {
    'A': [
        ([511.5, 486.5, 453.5, 441.5, 437.5, 427.0, 408.0, 400.0, 389.5, 377.0, 368.5, 359.0, 310.0, 274.0, 271.5, 226.5, 195.0, 189.0, 165.0, 107.0],
         [12, 16, 21, 23, 24, 25, 28, 30, 31, 33, 35, 36, 44, 50, 50, 57, 62, 63, 67, 76]),  # WT_LP
        ([590.0, 589.5, 589.5, 589.0, 589.0, 589.0, 588.5, 588.0, 588.0, 588.0, 578.5, 517.0, 511.5, 509.5, 475.5],
         [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 11, 12, 12, 18]),  # WT_SP
        ([510.5, 500.5, 481.5, 442.0, 431.5, 428.5, 373.0, 368.0, 358.0, 321.0, 236.5, 178.0, 144.0, 106.5],
         [12, 14, 17, 23, 25, 25, 34, 35, 36, 42, 56, 65, 70, 76]),  # KO_LP
        ([588.0, 586.5, 498.0, 475.5, 460.0, 385.5, 350.5, 322.5, 240.0],
         [0, 0, 14, 18, 20, 32, 38, 42, 55]),  # KO_SP
    ],
    'B': [
        ([1158.5, 1148.0, 1138.0, 1114.0, 1069.0, 1038.0, 1035.5, 1035.5, 1011.0, 1006.0, 1005.5, 998.5, 985.0, 937.0, 932.0, 896.0, 888.5, 855.0, 802.0],
         [30, 33, 35, 41, 52, 59, 60, 60, 66, 67, 67, 69, 72, 84, 85, 93, 95, 103, 116]),  # WT_LP
        ([1284.0, 1279.0, 1272.0, 1256.5, 1229.0, 1223.5, 1216.0, 1183.0, 1168.0, 1159.5, 1092.0, 1027.5, 976.5],
         [0, 1, 3, 7, 13, 15, 16, 24, 28, 30, 46, 62, 74]),  # WT_SP
        ([1218.0, 1137.5, 1120.5, 1118.0, 1113.0, 1107.5, 1098.0, 1079.5, 1072.5, 1061.5, 1047.5, 1046.5, 1028.0, 1011.0, 990.0, 986.0, 973.0, 959.5, 941.5, 899.5, 875.5],
         [16, 35, 39, 40, 41, 43, 45, 49, 51, 54, 57, 57, 62, 66, 71, 72, 75, 78, 82, 93, 98]),  # KO_LP
        ([1168.0, 1135.5, 1135.5, 1099.5, 1097.0, 1080.5, 1077.0, 1058.5, 1056.0, 1019.0, 989.0, 872.5],
         [28, 36, 36, 44, 45, 49, 50, 54, 55, 64, 71, 99]),  # KO_SP
    ],
}


def readings(panel, radius):
    zero, top, cap, sizes = {
        'A': (586.5, 83.5, 80, [20, 15, 14, 9]),
        'B': (1284.5, 785.5, 120, [19, 13, 21, 12]),
    }[panel]
    dots = []
    for (ys, ns), sign, size in zip(DATA[panel], (1, -1, -1, 1), sizes):
        assert len(ys) == len(ns) == size
        for y, n in zip(ys, ns):
            value = (F(zero) - F(y)) * cap / F(zero - top)
            assert n == max(0, int(value + F(1, 2)))
            dots.append((F(sign, size), range(max(0, n-radius), n+radius+1)))
    return dots


def bounds(dots, score):
    # Monotone score, with group denominators fixed even for zero scores.
    pairs = [sorted((w*score(xs[0]), w*score(xs[-1]))) for w, xs in dots]
    return tuple(map(sum, zip(*pairs)))


def retention(dots):
    assert bounds(dots, lambda x: x)[0] > 0
    # No allowed interval straddles 9 strictly. For any 0 < r < 1,
    # (x-9)+ - r*x decreases below 9 and increases above it.
    base = excess = F(0)
    for w, xs in dots:
        assert xs[-1] <= 9 or xs[0] >= 9
        x = xs[0] if (w > 0) == (xs[0] >= 9) else xs[-1]
        base += w*x
        excess += w*max(x-9, 0)
    r = excess/base
    assert 0 < r < 1
    # Exact lower certificate and attainable equality on the same readings.
    assert sum(min(w*(max(x-9, 0)-r*x) for x in xs) for w, xs in dots) == 0
    return r, base, excess


if __name__ == '__main__':
    print('panel radius measure argument lower upper')
    for panel in DATA:
        for radius in (0, 1, 2):
            dots = readings(panel, radius)
            for t in range(101):
                print(panel, radius, 'floor', t, *bounds(dots, lambda x: max(x-t, 0)))
            for k in (10, 60):
                print(panel, radius, 'at_least', k, *bounds(dots, lambda x: int(x >= k)))
            r, base, excess = retention(dots)
            print(panel, radius, 'min_ratio', 9, r, r)
            print(panel, radius, 'witness_I0_I9', 9, base, excess)
