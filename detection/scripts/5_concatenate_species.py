#!/usr/bin/env python3
"""
5_concatenate_species.py -- build one {Species}.combined_data.tsv per species.

Concatenates the per-viral-group *.annotated.tsv files produced by
4_intersect_genes-TEs_v3.py into the single per-species table that
../analysis/ consumes, adding the four provenance columns the downstream
scripts require.

WHY THIS EXISTS
---------------
For the published analysis this concatenation was done inline rather than by a
script, which left the pipeline with a gap between step 4 and the analysis
half. This script implements that step explicitly, enforcing the column
contract that was previously only documented in prose.

It is NOT the code that produced the published tables. The reference
implementation used for the paper is preserved in the paper's archived code
record (see README.md). The contract enforced here is identical, but if you are
reproducing the paper exactly, use the archived record.

OUTPUT COLUMNS
--------------
The columns emitted by step 4, in their original order, followed by:
  species       genus name, e.g. "Aedes"
  species_id    the join key, e.g. "Aedes_515" -- MUST match the Species_ID
                column of ../analysis/Genome_sizes.tsv exactly, or the species
                is silently dropped from the cross-species join
  virus_group   which of the higher-order viral groups the rows came from,
                written in SPACE form ("Riboviria nonRT", not
                "Riboviria_nonRT") -- see the note below
  source_file   basename of the *.annotated.tsv each row came from

TWO CONVENTIONS THAT MATTER
---------------------------
1. `virus_group` is emitted in space form. The detection half names its files
   with an underscore (`Riboviria_nonRT`), but SumEVEs_CrossSpecies_v4.py keys
   its group ordering and its colour palette on `Riboviria nonRT` with a space.
   An underscore here silently drops that group from the cross-species figures.

2. All fields are passed through as text, exactly as step 4 wrote them. Numeric
   columns are therefore not reformatted: a bitscore written as "309.0" upstream
   stays "309.0" rather than becoming "309". Every downstream consumer coerces
   these with pd.to_numeric, and the filtered EVE set was verified to be
   identical either way, so the difference is cosmetic. Faithful passthrough is
   preferred here because inferring dtypes also rewrites empty fields to NaN and
   strips leading zeros from scaffold names.

USAGE
-----
  # one species, group inferred from each filename
  python3 5_concatenate_species.py \
      -i original_tables/Aedes_aegypti \
      -o Annotated_tables/Aedes_aegypti.combined_data.tsv \
      --species Aedes --species-id Aedes_515

  # every species under a parent directory (one subdirectory per species)
  python3 5_concatenate_species.py \
      --batch original_tables -o Annotated_tables \
      --species-map species_map.tsv

species_map.tsv is a 3-column headered TSV: directory, species, species_id.
"""

import argparse
import os
import re
import sys

import pandas as pd

# The four columns this script appends, in order.
ADDED_COLUMNS = ["species", "species_id", "virus_group", "source_file"]

# Higher-order viral groups used in the published analysis. Filenames are
# expected to embed one of these; anything else is reported rather than guessed.
KNOWN_GROUPS = [
    "Adnaviria",
    "Duplodnaviria",
    "Monodnaviria",
    "Varidnaviria",
    "Pararnavirae",
    "Riboviria_nonRT",
]


def infer_virus_group(filename, known=KNOWN_GROUPS):
    """Return the viral group embedded in an *.annotated.tsv filename.

    Matches the longest known group name first, so 'Riboviria_nonRT' is not
    shadowed by a shorter prefix. Returns None when nothing matches.
    """
    base = os.path.basename(filename)
    for group in sorted(known, key=len, reverse=True):
        # tolerate the 'EEs' suffix the pipeline appends, e.g. AdnaviriaEEs
        if re.search(re.escape(group) + r"(EEs)?", base, flags=re.IGNORECASE):
            return group
    return None


def read_annotated(path):
    """Read one *.annotated.tsv as all-character data.

    Everything is read as str with no NA coercion: these rows are copied
    through to the analysis half unchanged, and letting pandas infer dtypes
    would rewrite empty fields, strip leading zeros from scaffold names, and
    turn gene-product text into NaN.
    """
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_values=[],
    )


def concatenate_species(in_dir, species, species_id, expect_groups=None):
    """Concatenate every *.annotated.tsv in in_dir into one DataFrame."""
    files = sorted(
        os.path.join(in_dir, f)
        for f in os.listdir(in_dir)
        if f.endswith(".annotated.tsv")
    )
    if not files:
        raise SystemExit(
            "ERROR: no *.annotated.tsv found in {}\n"
            "        Step 4 (4_intersect_genes-TEs_v3.py) must run first.".format(in_dir)
        )

    base_columns = None
    parts = []
    seen_groups = []

    for path in files:
        frame = read_annotated(path)

        if frame.empty:
            print("  {:<20} 0 rows (empty, skipped)".format(os.path.basename(path)))
            continue

        # The column set must be identical across groups, or a row-bind would
        # silently align the wrong fields.
        if base_columns is None:
            base_columns = list(frame.columns)
            if any(c in base_columns for c in ADDED_COLUMNS):
                raise SystemExit(
                    "ERROR: {} already contains one of {}.\n"
                    "        This file looks like it has been through this step "
                    "already.".format(os.path.basename(path), ADDED_COLUMNS)
                )
        elif list(frame.columns) != base_columns:
            missing = set(base_columns) - set(frame.columns)
            extra = set(frame.columns) - set(base_columns)
            raise SystemExit(
                "ERROR: column mismatch in {}\n"
                "        missing: {}\n"
                "        unexpected: {}\n"
                "        All *.annotated.tsv for one species must share a column "
                "set.".format(os.path.basename(path), sorted(missing), sorted(extra))
            )

        group = infer_virus_group(path)
        if group is None:
            raise SystemExit(
                "ERROR: cannot infer the viral group from filename {}\n"
                "        Expected one of: {}\n"
                "        Rename the file, or extend KNOWN_GROUPS in this "
                "script.".format(os.path.basename(path), ", ".join(KNOWN_GROUPS))
            )

        frame["species"] = species
        frame["species_id"] = species_id
        # Space form, not the underscore form used in filenames: the
        # cross-species summariser keys its group order and palette on
        # "Riboviria nonRT". See "TWO CONVENTIONS THAT MATTER" above.
        frame["virus_group"] = group.replace("_", " ")
        frame["source_file"] = os.path.basename(path)

        parts.append(frame)
        seen_groups.append(group)
        print("  {:<20} {:>7,} rows".format(group, len(frame)))

    if not parts:
        raise SystemExit(
            "ERROR: every *.annotated.tsv in {} was empty.".format(in_dir)
        )

    duplicated = {g for g in seen_groups if seen_groups.count(g) > 1}
    if duplicated:
        raise SystemExit(
            "ERROR: viral group(s) {} matched more than one input file.\n"
            "        Each group must appear exactly once per "
            "species.".format(sorted(duplicated))
        )

    if expect_groups:
        absent = [g for g in expect_groups if g not in seen_groups]
        if absent:
            print(
                "  WARNING: no input file for {}. The species will be summarised "
                "without {}.".format(
                    ", ".join(absent), "them" if len(absent) > 1 else "it"
                ),
                file=sys.stderr,
            )

    combined = pd.concat(parts, ignore_index=True)

    expected = base_columns + ADDED_COLUMNS
    if list(combined.columns) != expected:
        raise SystemExit(
            "ERROR: assembled column order is wrong.\n"
            "        got:      {}\n"
            "        expected: {}".format(list(combined.columns), expected)
        )

    return combined


def write_combined(frame, out_path):
    parent = os.path.dirname(os.path.abspath(out_path))
    if parent:
        os.makedirs(parent, exist_ok=True)
    # lineterminator="\n": the analysis half runs on Linux/WSL and CRLF in a
    # data file leaks a trailing \r into the last column's values.
    frame.to_csv(out_path, sep="\t", index=False, lineterminator="\n")


def read_species_map(path):
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    required = ["directory", "species", "species_id"]
    missing = [c for c in required if c not in frame.columns]
    if missing:
        raise SystemExit(
            "ERROR: {} is missing column(s): {}\n"
            "        Expected a headered TSV with: {}".format(
                path, ", ".join(missing), ", ".join(required)
            )
        )
    return frame


def main():
    parser = argparse.ArgumentParser(
        description="Concatenate per-viral-group *.annotated.tsv into "
        "{Species}.combined_data.tsv",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-i", "--input", help="directory of *.annotated.tsv for ONE species"
    )
    parser.add_argument(
        "--batch",
        help="parent directory with one subdirectory per species "
        "(requires --species-map)",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="output .tsv (single mode) or output directory (--batch mode)",
    )
    parser.add_argument("--species", help="genus name, e.g. Aedes (single mode)")
    parser.add_argument(
        "--species-id",
        help="join key, e.g. Aedes_515 -- must match Genome_sizes.tsv "
        "(single mode)",
    )
    parser.add_argument(
        "--species-map",
        help="TSV with columns: directory, species, species_id (--batch mode)",
    )
    parser.add_argument(
        "--expect-groups",
        default=",".join(KNOWN_GROUPS),
        help="comma-separated groups to warn about if absent; empty string "
        "disables the check (default: the six used in the paper)",
    )
    args = parser.parse_args()

    expect = [g for g in args.expect_groups.split(",") if g]

    if args.batch:
        if not args.species_map:
            parser.error("--batch requires --species-map")
        species_map = read_species_map(args.species_map)
        os.makedirs(args.output, exist_ok=True)
        written = []
        for row in species_map.itertuples(index=False):
            in_dir = os.path.join(args.batch, row.directory)
            if not os.path.isdir(in_dir):
                raise SystemExit("ERROR: no such directory: {}".format(in_dir))
            print("\n{} ({})".format(row.directory, row.species_id))
            combined = concatenate_species(
                in_dir, row.species, row.species_id, expect
            )
            out_path = os.path.join(
                args.output, "{}.combined_data.tsv".format(row.directory)
            )
            write_combined(combined, out_path)
            print("  -> {}  ({:,} rows)".format(out_path, len(combined)))
            written.append((row.species_id, len(combined)))

        print("\nWrote {} species:".format(len(written)))
        for species_id, n in written:
            print("  {:<22} {:>9,} rows".format(species_id, n))
        print(
            "\nCheck these species_id values against the Species_ID column of "
            "../analysis/Genome_sizes.tsv before running the analysis half."
        )
        return

    if not args.input:
        parser.error("either -i/--input or --batch is required")
    if not args.species or not args.species_id:
        parser.error("-i/--input requires --species and --species-id")

    print("{} ({})".format(args.input, args.species_id))
    combined = concatenate_species(args.input, args.species, args.species_id, expect)
    write_combined(combined, args.output)
    print("  -> {}  ({:,} rows)".format(args.output, len(combined)))
    print(
        "\nCheck that species_id '{}' matches a Species_ID in "
        "../analysis/Genome_sizes.tsv.".format(args.species_id)
    )


if __name__ == "__main__":
    main()
