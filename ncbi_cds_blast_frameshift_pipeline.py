#!/usr/bin/env python3
"""
Online NCBI CDS + BLAST pipeline.

The script reads accession numbers from Excel, fetches GenBank/CDS data in memory,
uses the Mauremys mutica CDS as the query, runs online NCBI BLAST against each
target accession, and writes only final CSV result tables by default.

Example:
  python ncbi_cds_blast_frameshift_pipeline.py ^
    --input-excel "C:\\Users\\divya\\Downloads\\12 Query species(Mauremys mutica as reference species).xlsx" ^
    --email "divyakirti1203@gmail.com" `
    --outdir ncbi_cds_results

Requirements:
  pip install biopython pandas openpyxl

No local BLAST database or downloaded FASTA/GenBank files are required in the
default online mode. Use --save-intermediate only if you want local copies.
"""

from __future__ import annotations

import argparse
import csv
from io import StringIO
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Iterable, Optional

import pandas as pd

Entrez = None
SeqIO = None
NCBIWWW = None
NCBIXML = None
CompoundLocation = None


STOP_CODONS = {"TAA", "TAG", "TGA"}


@dataclass
class InputRecord:
    species: str
    accession: str
    is_query: bool = False


@dataclass
class CdsQc:
    species: str
    accession: str
    cds_accession_label: str
    cds_length_nt: int
    cds_length_mod_3: int
    cds_feature_count: int
    cds_feature_note: str
    exon_count: str
    exon_count_method: str
    terminal_stop_present: bool
    internal_stop_count: int
    all_stop_codons: str
    possible_frameshift_by_cds: bool
    genbank_definition: str
    source_organism: str
    cds_fasta: str = ""
    genbank_file: str = ""


@dataclass
class BlastQc:
    species: str
    accession: str
    blast_status: str
    top_hit_percent_identity: str = ""
    top_hit_aligned_length: str = ""
    top_hit_evalue: str = ""
    top_hit_bitscore: str = ""
    query_range: str = ""
    subject_range: str = ""
    query_gap_bases: str = ""
    subject_gap_bases: str = ""
    non_triplet_query_gap_runs: str = ""
    non_triplet_subject_gap_runs: str = ""
    possible_frameshift_by_blast: str = ""


def clean_accession(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    text = str(value).strip()
    match = re.search(r"[A-Z]{1,3}_[0-9]+(?:\.[0-9]+)?|[A-Z]{1,4}[0-9]{5,}(?:\.[0-9]+)?", text)
    return match.group(0) if match else text


def read_accession_excel(path: Path, query_accession: Optional[str]) -> list[InputRecord]:
    raw = pd.read_excel(path, header=None, dtype=str)

    header_row = None
    for idx, row in raw.iterrows():
        values = [str(x).strip().lower() for x in row.tolist() if not pd.isna(x)]
        if any("accession" in v for v in values):
            header_row = idx
            break
    if header_row is None:
        raise ValueError("Could not find a header row containing 'Accession' in the Excel file.")

    df = pd.read_excel(path, header=header_row, dtype=str)
    df = df.dropna(how="all")

    species_col = next((c for c in df.columns if "species" in str(c).lower()), None)
    accession_col = next((c for c in df.columns if "accession" in str(c).lower()), None)
    if species_col is None or accession_col is None:
        raise ValueError(f"Could not identify species/accession columns. Columns found: {list(df.columns)}")

    records: list[InputRecord] = []
    for _, row in df.iterrows():
        species = "" if pd.isna(row[species_col]) else str(row[species_col]).strip()
        accession = clean_accession(row[accession_col])
        if not species or not accession:
            continue
        is_query = bool(re.search(r"mauremys\s+mutica", species, re.I))
        if query_accession and accession == query_accession:
            is_query = True
        records.append(InputRecord(species=species, accession=accession, is_query=is_query))

    if query_accession and not any(r.accession == query_accession for r in records):
        records.append(InputRecord(species="Mauremys mutica", accession=query_accession, is_query=True))

    if not records:
        raise ValueError("No accession rows were found in the Excel file.")
    if not any(r.is_query for r in records):
        raise ValueError(
            "No Mauremys mutica query row found. Add it to the sheet or pass --query-accession XM_045028190.1"
        )
    return records


def safe_name(text: str) -> str:
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", text.strip())
    return text.strip("_") or "record"


def entrez_fetch_genbank(accession: str, out_file: Optional[Path] = None, retries: int = 3, delay: float = 0.4):
    if out_file and out_file.exists() and out_file.stat().st_size > 0:
        return SeqIO.read(out_file, "genbank")

    last_error = None
    for attempt in range(1, retries + 1):
        try:
            with Entrez.efetch(db="nuccore", id=accession, rettype="gbwithparts", retmode="text") as handle:
                text = handle.read()
            if "LOCUS" not in text:
                raise RuntimeError(f"NCBI did not return a GenBank record for {accession}: {text[:200]}")
            if out_file:
                out_file.write_text(text, encoding="utf-8")
            time.sleep(delay)
            return SeqIO.read(StringIO(text), "genbank")
        except Exception as exc:  # noqa: BLE001
            last_error = exc
            time.sleep(delay * attempt)
    raise RuntimeError(f"Failed to download {accession} from NCBI after {retries} attempts: {last_error}")


def load_biopython() -> None:
    global Entrez, SeqIO, NCBIWWW, NCBIXML, CompoundLocation
    try:
        from Bio import Entrez as _Entrez
        from Bio import SeqIO as _SeqIO
        from Bio.Blast import NCBIWWW as _NCBIWWW
        from Bio.Blast import NCBIXML as _NCBIXML
        from Bio.SeqFeature import CompoundLocation as _CompoundLocation
    except ModuleNotFoundError as exc:
        raise SystemExit(
            "Missing dependency: Biopython.\n"
            "Install required packages with:\n"
            "  pip install biopython pandas openpyxl\n"
        ) from exc
    Entrez = _Entrez
    SeqIO = _SeqIO
    NCBIWWW = _NCBIWWW
    NCBIXML = _NCBIXML
    CompoundLocation = _CompoundLocation


def get_qualifier(feature: object, key: str) -> str:
    values = feature.qualifiers.get(key, [])
    return "; ".join(str(v) for v in values)


def pick_cds_feature(record) -> tuple[object, str]:
    cds_features = [f for f in record.features if f.type == "CDS"]
    if not cds_features:
        raise ValueError("No CDS feature found in GenBank record.")
    if len(cds_features) == 1:
        return cds_features[0], "single CDS feature"

    def cds_len(feature: object) -> int:
        try:
            return len(feature.extract(record.seq))
        except Exception:
            return 0

    cds_features.sort(key=cds_len, reverse=True)
    note = f"{len(cds_features)} CDS features found; selected longest CDS"
    return cds_features[0], note


def infer_exon_count(record, cds_feature: object) -> tuple[str, str]:
    exon_features = [f for f in record.features if f.type == "exon"]
    if exon_features:
        return str(len(exon_features)), "counted exon features in GenBank record"

    location = cds_feature.location
    if isinstance(location, CompoundLocation):
        return str(len(location.parts)), "counted joined CDS location parts"

    return "NA", "not annotated in this nucleotide record"


def scan_stop_codons(cds_seq: object) -> tuple[bool, list[str], list[str]]:
    seq = str(cds_seq).upper().replace("U", "T")
    complete_codons = len(seq) // 3
    stops: list[str] = []
    internal: list[str] = []
    for codon_index in range(complete_codons):
        start = codon_index * 3
        codon = seq[start : start + 3]
        if codon in STOP_CODONS:
            label = f"{codon}:cds_nt_{start + 1}-{start + 3}:codon_{codon_index + 1}"
            stops.append(label)
            if codon_index != complete_codons - 1:
                internal.append(label)
    terminal_stop = bool(complete_codons and seq[(complete_codons - 1) * 3 : complete_codons * 3] in STOP_CODONS)
    return terminal_stop, stops, internal


def write_fasta(record_id: str, description: str, sequence: object, path: Path) -> None:
    seq_text = str(sequence).upper()
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f">{record_id} {description}\n")
        for i in range(0, len(seq_text), 70):
            handle.write(seq_text[i : i + 70] + "\n")


def qc_one_record(input_record: InputRecord, outdir: Path, save_intermediate: bool) -> tuple[CdsQc, str]:
    gb_file: Optional[Path] = None
    fasta_file: Optional[Path] = None
    if save_intermediate:
        gb_dir = outdir / "genbank"
        fasta_dir = outdir / "cds_fasta"
        gb_dir.mkdir(parents=True, exist_ok=True)
        fasta_dir.mkdir(parents=True, exist_ok=True)
        prefix = f"{safe_name(input_record.species)}__{input_record.accession}"
        gb_file = gb_dir / f"{prefix}.gb"
        fasta_file = fasta_dir / f"{prefix}.cds.fasta"

    record = entrez_fetch_genbank(input_record.accession, gb_file)
    cds_feature, cds_note = pick_cds_feature(record)
    cds_seq = cds_feature.extract(record.seq)
    terminal_stop, all_stops, internal_stops = scan_stop_codons(cds_seq)
    exon_count, exon_method = infer_exon_count(record, cds_feature)

    gene = get_qualifier(cds_feature, "gene")
    product = get_qualifier(cds_feature, "product")
    protein_id = get_qualifier(cds_feature, "protein_id")
    if fasta_file:
        fasta_desc = f"{input_record.species} accession={input_record.accession} gene={gene} product={product} protein_id={protein_id}"
        write_fasta(input_record.accession, fasta_desc, cds_seq, fasta_file)

    length_mod = len(cds_seq) % 3
    possible_frameshift = bool(length_mod != 0 or internal_stops)

    qc = CdsQc(
        species=input_record.species,
        accession=input_record.accession,
        cds_accession_label=input_record.accession,
        cds_length_nt=len(cds_seq),
        cds_length_mod_3=length_mod,
        cds_feature_count=sum(1 for f in record.features if f.type == "CDS"),
        cds_feature_note=cds_note,
        exon_count=exon_count,
        exon_count_method=exon_method,
        terminal_stop_present=terminal_stop,
        internal_stop_count=len(internal_stops),
        all_stop_codons="; ".join(all_stops) if all_stops else "none",
        possible_frameshift_by_cds=possible_frameshift,
        genbank_definition=record.description,
        source_organism=record.annotations.get("organism", ""),
        cds_fasta=str(fasta_file) if fasta_file else "",
        genbank_file=str(gb_file) if gb_file else "",
    )
    return qc, str(cds_seq).upper()


def gap_runs(aligned_seq: str) -> list[int]:
    return [len(m.group(0)) for m in re.finditer(r"-+", aligned_seq)]


def run_blastn(query_fasta: Path, subject_fasta: Path, out_file: Path, blastn_path: str) -> BlastQc:
    cmd = [
        blastn_path,
        "-query",
        str(query_fasta),
        "-subject",
        str(subject_fasta),
        "-task",
        "blastn",
        "-outfmt",
        "6 qacc sacc pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq",
        "-max_hsps",
        "1",
        "-max_target_seqs",
        "1",
    ]
    result = subprocess.run(cmd, text=True, capture_output=True, check=False)
    if result.returncode != 0:
        return BlastQc(
            species="",
            accession=subject_fasta.stem,
            blast_status=f"blastn failed: {result.stderr.strip() or result.stdout.strip()}",
        )
    out_file.write_text(result.stdout, encoding="utf-8")
    if not result.stdout.strip():
        return BlastQc(species="", accession=subject_fasta.stem, blast_status="no BLAST hit")

    fields = result.stdout.splitlines()[0].split("\t")
    (
        _qacc,
        _sacc,
        pident,
        length,
        _mismatch,
        _gapopen,
        qstart,
        qend,
        sstart,
        send,
        evalue,
        bitscore,
        qseq,
        sseq,
    ) = fields
    q_runs = gap_runs(qseq)
    s_runs = gap_runs(sseq)
    q_non_triplet = [x for x in q_runs if x % 3 != 0]
    s_non_triplet = [x for x in s_runs if x % 3 != 0]
    possible = bool(q_non_triplet or s_non_triplet)
    return BlastQc(
        species="",
        accession=subject_fasta.stem,
        blast_status="ok",
        top_hit_percent_identity=pident,
        top_hit_aligned_length=length,
        top_hit_evalue=evalue,
        top_hit_bitscore=bitscore,
        query_range=f"{qstart}-{qend}",
        subject_range=f"{sstart}-{send}",
        query_gap_bases=str(sum(q_runs)),
        subject_gap_bases=str(sum(s_runs)),
        non_triplet_query_gap_runs=";".join(map(str, q_non_triplet)) or "none",
        non_triplet_subject_gap_runs=";".join(map(str, s_non_triplet)) or "none",
        possible_frameshift_by_blast=str(possible),
    )


def run_remote_blast(query_sequence: str, subject_accession: str, species: str, delay: float = 10.0) -> BlastQc:
    """Run online NCBI BLAST, restricting the search to one target accession."""
    try:
        entrez_query = f"{subject_accession}[Accession]"
        handle = NCBIWWW.qblast(
            program="blastn",
            database="nt",
            sequence=query_sequence,
            entrez_query=entrez_query,
            hitlist_size=1,
            expect=10,
            format_type="XML",
        )
        blast_record = NCBIXML.read(handle)
        time.sleep(delay)
    except Exception as exc:  # noqa: BLE001
        return BlastQc(
            species=species,
            accession=subject_accession,
            blast_status=f"remote BLAST failed: {exc}",
        )

    if not blast_record.alignments:
        return BlastQc(species=species, accession=subject_accession, blast_status="no BLAST hit")

    alignment = blast_record.alignments[0]
    if not alignment.hsps:
        return BlastQc(species=species, accession=subject_accession, blast_status="no HSP in BLAST hit")

    hsp = alignment.hsps[0]
    q_runs = gap_runs(hsp.query)
    s_runs = gap_runs(hsp.sbjct)
    q_non_triplet = [x for x in q_runs if x % 3 != 0]
    s_non_triplet = [x for x in s_runs if x % 3 != 0]
    possible = bool(q_non_triplet or s_non_triplet)
    aligned_len = len(hsp.query)
    pident = (100.0 * hsp.identities / aligned_len) if aligned_len else 0.0

    return BlastQc(
        species=species,
        accession=subject_accession,
        blast_status="ok_remote_ncbi_blast",
        top_hit_percent_identity=f"{pident:.3f}",
        top_hit_aligned_length=str(aligned_len),
        top_hit_evalue=str(hsp.expect),
        top_hit_bitscore=str(hsp.bits),
        query_range=f"{hsp.query_start}-{hsp.query_end}",
        subject_range=f"{hsp.sbjct_start}-{hsp.sbjct_end}",
        query_gap_bases=str(sum(q_runs)),
        subject_gap_bases=str(sum(s_runs)),
        non_triplet_query_gap_runs=";".join(map(str, q_non_triplet)) or "none",
        non_triplet_subject_gap_runs=";".join(map(str, s_non_triplet)) or "none",
        possible_frameshift_by_blast=str(possible),
    )


def write_csv(path: Path, rows: Iterable[object]) -> None:
    rows = list(rows)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0]).keys()))
        writer.writeheader()
        for row in rows:
            writer.writerow(asdict(row))


def main() -> int:
    parser = argparse.ArgumentParser(description="Online NCBI CDS + Mauremys mutica BLAST/QC pipeline")
    parser.add_argument("--input-excel", required=True, help="Excel file containing species and accession columns.")
    parser.add_argument("--email", required=True, help="Email address required by NCBI Entrez.")
    parser.add_argument("--outdir", default="ncbi_cds_results", help="Output directory.")
    parser.add_argument("--query-accession", default=None, help="Override Mauremys mutica query accession.")
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="Optional NCBI API key.")
    parser.add_argument(
        "--blast-mode",
        choices=["remote", "local", "skip"],
        default="remote",
        help="remote = online NCBI BLAST; local = local blastn using saved FASTA; skip = CDS QC only.",
    )
    parser.add_argument("--skip-blast", action="store_true", help="Legacy shortcut for --blast-mode skip.")
    parser.add_argument("--save-intermediate", action="store_true", help="Save GenBank and CDS FASTA files locally.")
    parser.add_argument("--blastn", default="blastn", help="Path to local blastn executable for --blast-mode local.")
    parser.add_argument("--remote-blast-delay", type=float, default=10.0, help="Seconds to pause between remote BLAST jobs.")
    args = parser.parse_args()
    if args.skip_blast:
        args.blast_mode = "skip"
    if args.blast_mode == "local" and not args.save_intermediate:
        args.save_intermediate = True

    load_biopython()
    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    records = read_accession_excel(Path(args.input_excel), args.query_accession)
    query_records = [r for r in records if r.is_query]
    query_record = query_records[0]

    print(f"Found {len(records)} accession records.")
    print(f"Using query: {query_record.species} / {query_record.accession}")
    print(f"BLAST mode: {args.blast_mode}")

    qc_rows: list[CdsQc] = []
    cds_sequences: dict[str, str] = {}
    errors: list[dict[str, str]] = []
    for rec in records:
        try:
            print(f"Online fetch/QC: {rec.species} ({rec.accession})")
            qc, cds_sequence = qc_one_record(rec, outdir, args.save_intermediate)
            qc_rows.append(qc)
            cds_sequences[rec.accession] = cds_sequence
        except Exception as exc:  # noqa: BLE001
            errors.append({"species": rec.species, "accession": rec.accession, "error": str(exc)})
            print(f"ERROR: {rec.accession}: {exc}", file=sys.stderr)

    write_csv(outdir / "cds_qc_summary.csv", qc_rows)
    if errors:
        with (outdir / "download_or_parse_errors.csv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["species", "accession", "error"])
            writer.writeheader()
            writer.writerows(errors)

    query_qc = next((row for row in qc_rows if row.accession == query_record.accession), None)
    if query_qc is None:
        print("Query sequence could not be downloaded/QC checked; cannot run BLAST.", file=sys.stderr)
        return 2

    query_sequence = cds_sequences.get(query_record.accession, "")
    blast_rows: list[BlastQc] = []
    if args.blast_mode == "skip":
        print("Skipping BLAST because --blast-mode skip was used.")
    elif args.blast_mode == "remote":
        for row in qc_rows:
            if row.accession == query_record.accession:
                continue
            print(f"Remote NCBI BLAST: Mauremys mutica query vs {row.species} ({row.accession})")
            blast_rows.append(
                run_remote_blast(
                    query_sequence=query_sequence,
                    subject_accession=row.accession,
                    species=row.species,
                    delay=args.remote_blast_delay,
                )
            )
        write_csv(outdir / "blast_frameshift_summary.csv", blast_rows)
    else:
        query_fasta = Path(query_qc.cds_fasta)
        blastn_path = shutil.which(args.blastn) or (args.blastn if Path(args.blastn).exists() else None)
        if not blastn_path:
            print("WARNING: blastn was not found on PATH. Install NCBI BLAST+ or use --blast-mode remote.", file=sys.stderr)
        else:
            blast_dir = outdir / "blast"
            blast_dir.mkdir(exist_ok=True)
            for row in qc_rows:
                subject_fasta = Path(row.cds_fasta)
                if row.accession == query_record.accession:
                    continue
                print(f"BLAST: Mauremys mutica query vs {row.species} ({row.accession})")
                blast = run_blastn(query_fasta, subject_fasta, blast_dir / f"{safe_name(row.species)}__{row.accession}.blast6.tsv", blastn_path)
                blast.species = row.species
                blast.accession = row.accession
                blast_rows.append(blast)
            write_csv(outdir / "blast_frameshift_summary.csv", blast_rows)

    print("\nDone.")
    print(f"CDS QC summary: {outdir / 'cds_qc_summary.csv'}")
    if args.save_intermediate:
        print(f"CDS FASTA files: {outdir / 'cds_fasta'}")
        print(f"GenBank files: {outdir / 'genbank'}")
    if blast_rows:
        print(f"BLAST summary: {outdir / 'blast_frameshift_summary.csv'}")
    if errors:
        print(f"Errors: {outdir / 'download_or_parse_errors.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
