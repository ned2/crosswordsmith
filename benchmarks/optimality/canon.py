"""One form per layout, so layouts from the model and the engine can be compared."""
def canon(P):
    lead = max(P, key=lambda x: (len(x["word"]), x["word"]))
    if lead["d"] == "down":
        P = [dict(word=x["word"], r=x["c"], c=x["r"], d="across" if x["d"] == "down" else "down") for x in P]
    r0, c0 = min(x["r"] for x in P), min(x["c"] for x in P)
    return frozenset((x["word"], x["r"] - r0, x["c"] - c0, x["d"]) for x in P)

