"""Convert a sequential PHYLIP file (name, whitespace, sequence on one line) to FASTA,
checking that every sequence has the declared length and the taxon count matches."""
import sys
src, dst = sys.argv[1], sys.argv[2]
with open(src) as f:
    ntax, nchar = map(int, f.readline().split())
    recs = []
    for line in f:
        if not line.strip():
            continue
        name, seq = line.split(None, 1)
        seq = "".join(seq.split())
        assert len(seq) == nchar, (src, name, len(seq), nchar)
        recs.append((name, seq))
assert len(recs) == ntax, (src, len(recs), ntax)
with open(dst, "w") as out:
    for name, seq in recs:
        out.write(f">{name}\n{seq}\n")
print(f"{src}: {ntax} x {nchar} OK")
