# Convertit certificat_{gauche,droite}.txt (format "i j k p/q") en script GP definissant Gt(u,y,tt).
import sys
src, dst = sys.argv[1], sys.argv[2]
with open(src) as f, open(dst, "w") as g:
    g.write("Gt=0;\n"); buf = []
    for line in f:
        if line.startswith("#") or line.startswith("degrees"): continue
        i, j, k, c = line.split(); int(i); int(j); int(k)
        buf.append(f"({c})*u^{i}*y^{j}*tt^{k}")
        if len(buf) == 500: g.write("Gt+=" + "+".join(buf) + ";\n"); buf = []
    if buf: g.write("Gt+=" + "+".join(buf) + ";\n")
