"""Retrospective support-family transfer using Satter, Table 3.1 (see README)."""

from statistics import mean

# Order is the reference support and the three calcination treatments.
TREATMENTS = ("reference", "700", "800", "900")
# BET surface area of the Pt catalyst (m²/g), CO2 yield (%) at 300 min.
DATA = {
    "SBA-15": ((867, 723, 572, 252), (16, 18, 28, 15)),
    "A380": ((392, 325, 313, 240), (11, 16, 17, 18)),
}


def predict(train_area, train_yield, test_area):
    x = [a / train_area[0] for a in train_area]
    xm, ym = mean(x), mean(train_yield)
    slope = sum((a - xm) * (y - ym) for a, y in zip(x, train_yield, strict=True))
    slope /= sum((a - xm) ** 2 for a in x)
    return {
        "constant": [ym] * len(test_area),
        "same treatment": train_yield,
        "relative area": [ym + slope * (a / test_area[0] - xm) for a in test_area],
    }


def score(pred, actual):
    mae = mean(abs(p - a) for p, a in zip(pred, actual, strict=True))
    best = [i for i, p in enumerate(pred) if p == max(pred)]
    gap = max(actual) - mean(actual[i] for i in best)
    return mae, "/".join(TREATMENTS[i] for i in best), gap


def run():
    for train, test in (("A380", "SBA-15"), ("SBA-15", "A380")):
        area, actual = DATA[test]
        for model, pred in predict(*DATA[train], area).items():
            mae, selected, gap = score(pred, actual)
            print(f"{test},{model},{mae:.2f},{selected},{gap:.2f}")


if __name__ == "__main__":
    print("held_out,model,mae_pp,pick,gap_pp")
    run()
