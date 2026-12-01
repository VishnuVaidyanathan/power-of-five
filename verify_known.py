"""Check the four known solutions of a^5 + b^5 + c^5 + d^5 = e^5 by exact arithmetic."""

KNOWN = [
    ((27, 84, 110, 133), 144, "Lander and Parkin, 1966"),
    ((55, 3183, 28969, 85282), 85359, "Frye, 2004"),
    ((-220, 5027, 6237, 14068), 14132, "Scher and Seidl, 1996"),
    ((719115, 1331622, -1340632, 1956213), 1956878, "Braun, 2026"),
]

if __name__ == "__main__":
    for four, e, who in KNOWN:
        ok = sum(x**5 for x in four) == e**5
        k = e - max(four)
        print(f"{'OK ' if ok else 'BAD'} e={e:>8}  k=e-d={k:>4}  {four}  ({who})")
        assert ok
