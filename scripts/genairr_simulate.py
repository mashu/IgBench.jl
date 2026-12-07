#!/usr/bin/env python3
"""Export GenAIRR germlines and simulate AIRR TSV for IgBench panels.

Coordinates are written with airr_strict=True (1-based inclusive), matching
IgBench / AIRR rearrangement schema.

Gold V/D/J calls are GenAIRR's AIRR `*_call` fields (comma-separated tie sets
when alleles are indistinguishable). IgBench scores them with Jaccard on
allele sets.

Bundled rhesus IGH V anchors are often unset (anchor=0); simulation uses
allow_curatable_refdata() so those alleles remain usable.

SHM rate approximates IgSim isotypes (not identical distributions):
  IgM ≈ 0.015, IgG ≈ 0.07  (mean body SHM under IgSim shm_igm / shm_igg gates).

Indel rate uses polymerase_indels with an empirical count distribution so a
fraction indel_p of reads get one indel (default 0.003).
"""

from __future__ import annotations

import argparse
import gzip
import os
import random
import sys
from pathlib import Path


def _open_out(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "wt", encoding="utf-8")
    return open(path, "w", encoding="utf-8")


def resolve_config(name: str):
    import GenAIRR as ga

    return ga.Experiment.on(name)


def cmd_export_germline(args: argparse.Namespace) -> int:
    import GenAIRR as ga

    exp = resolve_config(args.config)
    rd = exp.refdata
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    def write_pool(path: Path, n: int, getter):
        with open(path, "w", encoding="utf-8") as fh:
            for i in range(n):
                allele = getter(i)
                seq = allele.seq()
                if isinstance(seq, (bytes, bytearray)):
                    seq = seq.decode("ascii")
                fh.write(f">{allele.name}\n{seq.upper()}\n")

    write_pool(out / "V.fasta", rd.v_pool_size(), rd.v_allele)
    if rd.has_d():
        write_pool(out / "D.fasta", rd.d_pool_size(), rd.d_allele)
    else:
        (out / "D.fasta").write_text("", encoding="utf-8")
    write_pool(out / "J.fasta", rd.j_pool_size(), rd.j_allele)

    # NCBI IgBLAST aux: name, coding-frame start (0-based), chain type, CDR3 stop (0-based).
    # GenAIRR J.anchor is the 0-based first base of the conserved W/F codon.
    cfg = args.config.lower()
    if "igk" in cfg:
        j_chain = "JK"
    elif "igl" in cfg:
        j_chain = "JL"
    elif "tcrb" in cfg or "trb" in cfg:
        j_chain = "JB"
    elif "tcra" in cfg or "tra" in cfg:
        j_chain = "JA"
    else:
        j_chain = "JH"
    aux_path = out / "gl.aux"
    with open(aux_path, "w", encoding="utf-8") as fh:
        fh.write("# GenAIRR-exported J anchors for IgBLAST\n")
        fh.write("# name\tframe\tchain\tcdr3_stop (0-based)\n")
        for i in range(rd.j_pool_size()):
            j = rd.j_allele(i)
            anchor = int(j.anchor)
            if anchor <= 0:
                continue
            frame = anchor % 3
            cdr3_stop = anchor - 1
            fh.write(f"{j.name}\t{frame}\t{j_chain}\t{cdr3_stop}\n")

    meta = out / "manifest.txt"
    meta.write_text(
        f"config={args.config}\n"
        f"v={rd.v_pool_size()}\n"
        f"d={rd.d_pool_size() if rd.has_d() else 0}\n"
        f"j={rd.j_pool_size()}\n"
        f"genairr={getattr(ga, '__version__', 'unknown')}\n",
        encoding="utf-8",
    )
    print(f"wrote germline under {out}", file=sys.stderr)
    return 0


def _append_flank3(records, flank: int, seed: int) -> None:
    if flank <= 0:
        return
    rng = random.Random(seed ^ 0xF1A11)
    bases = "ACGT"
    for rec in records:
        seq = rec.get("sequence") or ""
        extra = "".join(rng.choice(bases) for _ in range(flank))
        rec["sequence"] = seq + extra


# Paper GenAIRR matrix scenarios (swig/benchmarks/genairr/genairr_bench.py).
_SCENARIOS = {
    "naive": lambda e: e,
    "shm2": lambda e: e.mutate(model="s5f", rate=0.02),
    "shm5": lambda e: e.mutate(model="s5f", rate=0.05),
    "shm10": lambda e: e.mutate(model="s5f", rate=0.10),
    "realistic": lambda e: (
        e.mutate(model="s5f", rate=0.05)
        .primer_trim_5prime(length=(0, 15))
        .primer_trim_3prime(length=(0, 5))
        .polymerase_indels(count=(0, 1), insertion_prob=0.5)
        .pcr_amplify(rate=0.002)
        .sequencing_errors(rate=0.002)
        .ambiguous_base_calls(count=(0, 2))
    ),
    "tcr_realistic": lambda e: (
        e.primer_trim_5prime(length=(0, 15))
        .primer_trim_3prime(length=(0, 5))
        .polymerase_indels(count=(0, 1), insertion_prob=0.5)
        .pcr_amplify(rate=0.002)
        .sequencing_errors(rate=0.002)
        .ambiguous_base_calls(count=(0, 2))
    ),
}


def cmd_simulate(args: argparse.Namespace) -> int:
    import GenAIRR as ga

    scenario = (args.scenario or "").strip().lower()
    indel_p = float(args.indel_p)
    if not (0.0 <= indel_p <= 1.0):
        raise SystemExit(f"--indel-p must be in [0, 1], got {indel_p}")
    shm = float(args.shm_rate)
    if shm < 0.0:
        raise SystemExit(f"--shm-rate must be >= 0, got {shm}")

    exp = (
        resolve_config(args.config)
        .allow_curatable_refdata()
        .recombine()
    )
    if scenario:
        if scenario not in _SCENARIOS:
            raise SystemExit(
                f"unknown --scenario {scenario!r}; choose from {sorted(_SCENARIOS)}"
            )
        exp = _SCENARIOS[scenario](exp)
        tag = f"scenario={scenario}"
    else:
        if shm > 0.0:
            exp = exp.mutate(model=args.mutation_model, rate=shm)
        if indel_p > 0.0:
            # Fraction indel_p of reads get exactly one polymerase indel.
            exp = exp.polymerase_indels(
                count=[(0, 1.0 - indel_p), (1, indel_p)],
                insertion_prob=0.5,
            )
        tag = f"shm={shm} indel_p={indel_p}"
    if args.productive_only:
        exp = exp.productive_only()

    result = exp.run_records(n=int(args.n), seed=int(args.seed))
    _append_flank3(result, int(args.flank3), int(args.seed))

    out = args.out
    parent = os.path.dirname(out)
    if parent:
        os.makedirs(parent, exist_ok=True)

    # SimulationResult.to_tsv does not gzip; write via temp then compress if needed.
    if out.endswith(".gz"):
        tmp = out[:-3]
        result.to_tsv(tmp, airr_strict=True)
        with open(tmp, "rb") as src, gzip.open(out, "wb") as dst:
            dst.writelines(src)
        os.remove(tmp)
    else:
        result.to_tsv(out, airr_strict=True)

    print(
        f"wrote {len(result)} records → {out} "
        f"(config={args.config} {tag} flank3={args.flank3})",
        file=sys.stderr,
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)

    e = sub.add_parser("export-germline", help="Write V/D/J FASTA + IgBLAST aux")
    e.add_argument("--config", default="rhesus_igh")
    e.add_argument("--out-dir", required=True)
    e.set_defaults(func=cmd_export_germline)

    s = sub.add_parser("simulate", help="Simulate AIRR TSV (.gz ok)")
    s.add_argument("--config", default="rhesus_igh")
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--seed", type=int, default=1)
    s.add_argument("--scenario", default="",
                   help="Paper GenAIRR scenario (naive/shm2/shm5/shm10/realistic/"
                        "tcr_realistic). When set, overrides --shm-rate/--indel-p.")
    s.add_argument("--shm-rate", type=float, default=0.015,
                   help="Per-base SHM rate (IgM≈0.015, IgG≈0.07); ignored if --scenario")
    s.add_argument("--indel-p", type=float, default=0.003,
                   help="Fraction of reads with one polymerase indel; ignored if --scenario")
    s.add_argument("--mutation-model", default="s5f", choices=("s5f", "uniform"))
    s.add_argument("--flank3", type=int, default=80,
                   help="Random 3′ bases after J so IgBench place_constant can fire")
    s.add_argument("--productive-only", action=argparse.BooleanOptionalAction, default=False,
                   help="Reject non-productive finals (slow under high SHM; off by default)")
    s.add_argument("--out", required=True)
    s.set_defaults(func=cmd_simulate)

    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
