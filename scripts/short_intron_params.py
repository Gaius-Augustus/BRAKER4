#!/usr/bin/env python3
"""Let an AUGUSTUS species predict introns from N bp ([PARAMS] min_intron_len).

AUGUSTUS has two limits on the intron length:

- min_intron_len (default 39): intron hints shorter than this are ignored
  ("intron hint is too short", extrinsicinfo.cc).
- The intron model (intronmodel.cc) places the donor window
  (2 + /Constant/dss_end bases), the acceptor windows
  (/Constant/ass_upwindow_size + /Constant/ass_start + 2 bases) and at
  least one more base inside the intron. With the generic parameters that
  new_species.pl copies (dss_end 4, ass_upwindow_size 30, ass_start 3) the
  shortest intron AUGUSTUS can predict is 4 + 4 + 30 + 3 + 1 = 42 bp, with or
  without hints. Tested in the BRAKER3 3.1.5 image on synthetic genes with
  15, 20 and 25 bp introns: every intron of length N was predicted when
  4 + dss_end + ass_upwindow_size + ass_start + 1 <= N, none or only some
  when the sum was one larger.

For a new species, edit_parameters() sets min_intron_len N and shrinks the
windows only as far as needed: first ass_upwindow_size, down to 8; below
that ass_start and then dss_end, down to 1 each (as in the AUGUSTUS species
Paramecium_tetraurelia: dss_end 1, ass_start 1, ass_upwindow_size 13). The
ranges of these three parameters in <species>_metapars.cfg are capped at
the new values, so that optimize_augustus.pl cannot make the windows
larger again.

Usage:
  short_intron_params.py --min-intron-len N --parameters P.cfg [--metapars M.cfg]
                         [--record FILE]
  short_intron_params.py --min-intron-len N --parameters P.cfg --check-only

--check-only changes nothing; it prints a WARNING (exit status 0) when the
species cannot use introns of N bp, for a species that existed before.
--record writes the old and new values as a TSV (parameter, old, new) for
the report.
"""

import argparse
import os
import re
import sys

WINDOWS = ("/Constant/dss_end", "/Constant/ass_upwindow_size", "/Constant/ass_start")
# defaults of the AUGUSTUS code (Constant::init) when a key is missing
CODE_DEFAULTS = {"/Constant/dss_end": 4, "/Constant/ass_upwindow_size": 30,
                 "/Constant/ass_start": 3, "min_intron_len": 39}
DSS_MIDDLE = 2
ASS_MIDDLE = 2
UPWINDOW_FLOOR = 8


def model_minimum(dss_end, ass_upwindow_size, ass_start):
    """Shortest intron the AUGUSTUS intron model can predict."""
    return DSS_MIDDLE + dss_end + ass_upwindow_size + ass_start + ASS_MIDDLE + 1


def new_windows(n, dss_end, ass_upwindow_size, ass_start):
    """Smallest change of (dss_end, ass_upwindow_size, ass_start) so that
    model_minimum() <= n. Values are never raised."""
    budget = n - DSS_MIDDLE - ASS_MIDDLE - 1  # dss_end + upwindow + ass_start
    if dss_end + ass_upwindow_size + ass_start <= budget:
        return dss_end, ass_upwindow_size, ass_start
    up = budget - dss_end - ass_start
    if up >= UPWINDOW_FLOOR:
        return dss_end, up, ass_start
    up = min(ass_upwindow_size, UPWINDOW_FLOOR)
    rest = budget - up  # for dss_end + ass_start
    a = max(1, min(ass_start, rest - dss_end))
    d = max(1, min(dss_end, rest - a))
    if d + up + a > budget:
        # n below 15: the upstream window goes below the floor
        up = max(1, budget - d - a)
    if d + up + a > budget:
        raise ValueError(f"no splice-site windows fit an intron of {n} bp")
    return d, up, a


def _value_re(key):
    return re.compile(r"^(" + re.escape(key) + r"[ \t]+)(\S+)", re.M)


def read_value(text, key):
    m = _value_re(key).search(text)
    return int(m.group(2)) if m else None


def set_value(text, key, value):
    """Replace the value of key (first column), keeping spacing and
    comment, or append the key at the end."""
    rx = _value_re(key)
    if rx.search(text):
        return rx.sub(lambda m: m.group(1) + str(value), text, count=1)
    if text and not text.endswith("\n"):
        text += "\n"
    return text + f"{key} {value}\n"


def current_windows(text):
    return tuple(read_value(text, k) if read_value(text, k) is not None else CODE_DEFAULTS[k]
                 for k in WINDOWS)


def cap_metapars(text, caps):
    """Cap the upper end of integer ranges ("lo"-"hi") of the given
    parameters in a metapars.cfg."""
    for key, cap in caps.items():
        rx = re.compile(r'^(' + re.escape(key) + r'[ \t]+)"(\d+)"-"(\d+)"', re.M)

        def repl(m):
            lo, hi = int(m.group(2)), int(m.group(3))
            hi = min(hi, cap)
            lo = min(lo, hi)
            return f'{m.group(1)}"{lo}"-"{hi}"'
        text = rx.sub(repl, text, count=1)
    return text


def edit_parameters(params_text, n, metapars_text=None):
    """Return (new parameters text, new metapars text or None, changes),
    changes being a list of (key, old, new)."""
    d0, u0, a0 = current_windows(params_text)
    d, u, a = new_windows(n, d0, u0, a0)
    changes = []
    old_mil = read_value(params_text, "min_intron_len")
    text = set_value(params_text, "min_intron_len", n)
    changes.append(("min_intron_len", old_mil if old_mil is not None else CODE_DEFAULTS["min_intron_len"], n))
    for key, old, new in zip(WINDOWS, (d0, u0, a0), (d, u, a)):
        text = set_value(text, key, new)
        changes.append((key, old, new))
    # /IntronModel/d must stay above the windows (it is 100 or more in
    # practice; the windows only shrink)
    dval = read_value(text, "/IntronModel/d")
    if dval is not None and dval <= DSS_MIDDLE + d + u + a + ASS_MIDDLE:
        raise ValueError(f"/IntronModel/d {dval} is not larger than the splice-site windows")
    new_meta = None
    if metapars_text is not None:
        new_meta = cap_metapars(metapars_text, dict(zip(WINDOWS, (d, u, a))))
    return text, new_meta, changes


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--min-intron-len", type=int, required=True)
    ap.add_argument("--parameters", required=True, help="<species>_parameters.cfg")
    ap.add_argument("--metapars", help="<species>_metapars.cfg (ranges capped)")
    ap.add_argument("--record", help="write parameter, old and new value as TSV")
    ap.add_argument("--check-only", action="store_true")
    args = ap.parse_args(argv)
    n = args.min_intron_len

    with open(args.parameters) as fh:
        params_text = fh.read()

    if args.check_only:
        mil = read_value(params_text, "min_intron_len")
        mil = CODE_DEFAULTS["min_intron_len"] if mil is None else mil
        model_min = model_minimum(*current_windows(params_text))
        if mil > n or model_min > n:
            print(f"WARNING: the AUGUSTUS species in {args.parameters} existed before and is "
                  f"not changed. It ignores intron hints shorter than {mil} bp (min_intron_len) "
                  f"and cannot predict introns shorter than {model_min} bp (splice-site "
                  f"windows), above min_intron_len = {n}. Start in a new directory or remove "
                  "the species to train one for short introns.")
        else:
            print(f"[INFO] The existing AUGUSTUS species admits introns from {max(mil, model_min)} bp.")
        return 0

    metapars_text = None
    if args.metapars:
        if os.path.isfile(args.metapars):
            with open(args.metapars) as fh:
                metapars_text = fh.read()
        else:
            print(f"[INFO] {args.metapars} does not exist; no ranges to cap")
            args.metapars = None
    new_params, new_meta, changes = edit_parameters(params_text, n, metapars_text)
    with open(args.parameters, "w") as fh:
        fh.write(new_params)
    if new_meta is not None:
        with open(args.metapars, "w") as fh:
            fh.write(new_meta)
    for key, old, new in changes:
        print(f"[INFO] {key}: {old} -> {new}")
    d, u, a = current_windows(new_params)
    print(f"[INFO] Shortest intron of the AUGUSTUS intron model: {model_minimum(d, u, a)} bp")
    if args.metapars:
        print(f"[INFO] Ranges of {', '.join(WINDOWS)} in {args.metapars} capped at these values")
    if args.record:
        with open(args.record, "w") as fh:
            fh.write("parameter\told\tnew\n")
            for key, old, new in changes:
                fh.write(f"{key}\t{old}\t{new}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
