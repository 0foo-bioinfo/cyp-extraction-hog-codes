"""Reads config.toml (next to this file) for the scripts. Relative paths are relative to the repo."""
import csv
import os
import tomllib

ROOT = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(ROOT, "config.toml"), "rb") as f:
    C = tomllib.load(f)


def path(p):
    return p if os.path.isabs(p) else os.path.join(ROOT, p)


GENOMES = path(C["inputs"]["genomes"])
INTERMEDIATES = path(C["outputs"]["intermediate_artifacts"])
ZSTD = C["tools"]["zstd"]
RUN = C["run"]


def stems():
    """The genomes, from the genome list."""
    return [r["stem"] for r in csv.DictReader(open(GENOMES), delimiter="\t")]


def gff(stem):
    return path(C["inputs"]["gff"].format(stem=stem))


def proteins(stem):
    return path(C["inputs"]["proteins"].format(stem=stem))


def cypome_dir(stem):
    return path(C["outputs"]["cypome_dir"].format(stem=stem))
