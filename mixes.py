"""Kernel directions for fixed projections and for uniform transversality."""
DIRECTIONS = {"A": ({0: -1, 2: 51}, {2: 56, 6: 1}),
              "B": ({7: 1, 12: -18, 20: 112},)}

UNIFORM = {"A": {0: -500, 2: 25500, 13: -1},
           "B": {7: 40, 11: 1, 12: -720, 20: 4480}}
ALL = {k: v+(UNIFORM[k],) for k,v in DIRECTIONS.items()}
