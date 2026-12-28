#!/usr/bin/env python3
"""
Script Name: get_etp_hints.py
Description: Collect the AUGUSTUS hints of a GeneMark-ETP run in one file:
             the protein hints of the non-HC regions (moved back to genome
             coordinates with GeneMark-ETP's format_back.pl), the RNA-Seq
             hints, and the protein hints of the HC genes.
Author: Lars Gabriel (get_etp_hints.py in BRAKER, scripts/), changed for
        BRAKER4

BRAKER4 runs this copy instead of the one in the braker3 container. The
container's script lists rnaseq/hints/hintsfile_merged.gff twice in its cat
command, so that join_mult_hints.pl gave every RNA-Seq intron hint twice its
multiplicity (BRAKER4 issue #133). Here the file is written once. Input files
that do not exist are reported on stderr and skipped, as before (cat did the
same); the exit code is then 1, and the calling rule decides.

This program is free software; you can redistribute it and/or modify
it under the terms of the Artistic License.
"""
import argparse
import os
import shutil
import subprocess as sp
import sys

ETP_SUB_DIRS = {'hc', 'model', 'nonhc', 'penalty'}


class GeneMarkDirNotFound(Exception):
    pass


class ScriptNotFound(Exception):
    pass


def find_etp_sub_dir(etp_wdir):
    """Name of the directory in etp_wdir that holds hc/, model/, nonhc/ and
    penalty/. gmetp.pl names it after the protein file."""
    if os.path.exists(os.path.join(etp_wdir, 'proteins.fa')):
        return 'proteins.fa'
    for d in sorted(os.listdir(etp_wdir)):
        path = os.path.join(etp_wdir, d)
        if os.path.isdir(path) and ETP_SUB_DIRS.issubset(os.listdir(path)):
            return d
    raise GeneMarkDirNotFound(
        f'ERROR: {etp_wdir} doesn\'t seem to be the working directory '
        'of a GeneMark-ETP run.')


def hint_sources(etp_wdir, etp_sub_dir):
    """(non-HC protein hints, its trace file, [files that are copied as they
    are]). Each file is listed once."""
    nonhc = os.path.join(etp_wdir, etp_sub_dir, 'nonhc')
    hints = os.path.join(etp_wdir, 'rnaseq', 'hints')
    return (
        os.path.join(nonhc, 'prothint', 'prothint_augustus.gff'),
        os.path.join(nonhc, 'nonhc.trace'),
        [
            # RNA-Seq hints
            os.path.join(hints, 'hintsfile_merged.gff'),
            # protein hints of the HC genes
            os.path.join(hints, etp_sub_dir, 'prothint', 'prothint_augustus.gff'),
        ],
    )


def write_hints(genemark_scripts, etp_wdir, out):
    """Write the hints file. Returns the number of inputs that were missing
    or could not be converted."""
    etp_sub_dir = find_etp_sub_dir(etp_wdir)
    format_back = os.path.join(genemark_scripts, 'format_back.pl')
    if not os.path.exists(format_back):
        raise ScriptNotFound(
            f'The script format_back.pl was not found in {genemark_scripts}.')

    nonhc_hints, nonhc_trace, plain = hint_sources(etp_wdir, etp_sub_dir)
    problems = 0
    with open(out, 'wb') as out_handle:
        # non-HC protein hints: coordinates of the non-HC regions -> genome
        missing = [f for f in (nonhc_hints, nonhc_trace) if not os.path.exists(f)]
        if missing:
            for f in missing:
                sys.stderr.write(f'WARNING: {f} does not exist, no non-HC '
                                 'protein hints are written.\n')
            problems += 1
        else:
            result = sp.run([format_back, nonhc_hints, nonhc_trace],
                            stdout=out_handle)
            if result.returncode != 0:
                sys.stderr.write(f'WARNING: {format_back} ended with exit code '
                                 f'{result.returncode}.\n')
                problems += 1
            out_handle.flush()

        for path in plain:
            if not os.path.exists(path):
                sys.stderr.write(f'WARNING: {path} does not exist, skipped.\n')
                problems += 1
                continue
            with open(path, 'rb') as in_handle:
                shutil.copyfileobj(in_handle, out_handle)
    return problems


def parseCmd():
    """Parse command line arguments

    Returns:
        dictionary: Dictionary with arguments
    """
    parser = argparse.ArgumentParser(
        description='Fetch extrinsic evidence hints for AUGUSTUS from a '
                    'GeneMark-ETP run.')
    parser.add_argument('--genemark_scripts', type=str, required=True,
                        help='Path to the GeneMark-ETP scripts (the directory '
                             'with format_back.pl)')
    parser.add_argument('--etp_wdir', type=str, required=True,
                        help='Working directory of a GeneMark-ETP run')
    parser.add_argument('--out', type=str, required=True,
                        help='Output hints file in AUGUSTUS format; an '
                             'existing file is replaced.')
    return parser.parse_args()


def main():
    args = parseCmd()
    problems = write_hints(args.genemark_scripts, args.etp_wdir, args.out)
    return 1 if problems else 0


if __name__ == '__main__':
    sys.exit(main())
