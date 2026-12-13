"""Recreate the embedded critical-scale plot. No plotting package needed.

The logarithms only determine printed locations. The proof uses brackets.txt
at full precision and does not read the figure.
"""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from pathlib import Path


def picture():
    data = {n: defaultdict(list) for n in "AB"}
    path = Path(__file__).with_name("brackets.txt")
    for line in path.read_text(encoding="ascii").splitlines():
        name,center,*indices = line.split()
        data[name][tuple(map(int,indices))].append(D(center))
    yield r"\begin{picture}(149,69)"
    for name,x0 in (("A",13),("B",89)):
        def pos(t):
            with localcontext() as ctx:
                ctx.prec=48
                x=x0+D(54)*(D(t)*50).ln()/D(250).ln()
                return f"{x:.3f}"

        rows = sorted(data[name].items())
        assert len(rows)==14
        yield r"\color{ink!22}\linethickness{0.25pt}"
        yield rf"\multiput({x0},7)(0,4){{14}}{{\line(1,0){{54}}}}"
        for tick in ("0.02","0.05","0.1","0.2","0.5","1","2","5"):
            x=pos(tick)
            yield rf"\put({x},5){{\line(0,1){{56}}}}"
            yield rf"\put({x},2){{\makebox(0,0){{\color{{ink}}\({tick}\)}}}}"
        count=sum(map(len,data[name].values()))
        yield r"\color{ink}"
        yield rf"\put({x0+27},66){{\makebox(0,0){{\small\bfseries {name}\quad {count} critical scales}}}}"
        for j,(indices,ts) in enumerate(rows):
            y=59-4*j
            group=",".join(map(str,indices))
            yield rf"\put({x0-2},{y}){{\makebox(0,0)[r]{{\({group}\)}}}}"
            yield rf"\put({x0+57},{y}){{\makebox(0,0){{\({len(ts)}\)}}}}"
        yield r"\color{shared}\linethickness{0.46pt}"
        for j,(indices,ts) in enumerate(rows):
            for t in ts:
                assert D(".02")<t<5
                yield rf"\put({pos(t)},{58-4*j}){{\line(0,1){{2}}}}"
    yield r"\end{picture}"


if __name__=="__main__":
    print("\n".join(picture()))
