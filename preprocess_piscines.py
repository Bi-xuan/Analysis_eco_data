"""Fill absent taxa, transform densities with asinh, and center across ponds."""

import csv
from collections import defaultdict
from pathlib import Path
from math import asinh
from statistics import mean, median


DATA_DIR = Path(__file__).resolve().parent / "Dataset" / "piscines"
SOURCE = DATA_DIR / "TableAbundance_filtered_cooccurrence_selected.txt"
OUTPUT = SOURCE.with_name(SOURCE.stem + "_cleaned.txt")
DENSITY = "totDensity_nr_m3"


def preprocess(rows):
    """Center each taxon on its transformed scale within each sampling date."""
    ponds = defaultdict(set)
    taxa = defaultdict(set)
    observations = defaultdict(dict)
    for row in rows:
        date, group = row["date"], row["samplingType"]
        pond, taxon = int(row["lakeNr"]), row["taxon"]
        ponds[date].add(pond)
        taxa[date, group].add(taxon)
        value = row[DENSITY].strip()
        if value in {"", "NA", "NaN"}:
            continue
        sample = observations[date, group]
        if (taxon, pond) in sample:
            raise ValueError(f"Duplicate density for {date}, {group}, {pond}, {taxon}")
        sample[taxon, pond] = float(value)

    for (date, group), species in sorted(taxa.items()):
        sites = sorted(ponds[date])
        sample = observations[date, group]
        if len(sites) != 16:
            raise ValueError(f"Expected 16 ponds for {date}, found {len(sites)}")

        for taxon in sorted(species):
            densities = [sample.get((taxon, pond), 0.0) for pond in sites]
            positive = [value for value in densities if value > 0]
            # An entirely absent taxon stays zero at every site.
            scale = median(positive) if positive else 1.0
            transformed = [asinh(value / scale) for value in densities]
            average = mean(transformed)
            for pond, value in zip(sites, transformed):
                yield date, group, taxon, pond, value - average


def main():
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        result = list(preprocess(csv.DictReader(stream, delimiter="\t")))
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["date", "samplingType", "taxon", "lakeNr", DENSITY])
        writer.writerows(result)
    print(f"Saved {len(result)} centered densities to {OUTPUT}")


if __name__ == "__main__":
    main()
