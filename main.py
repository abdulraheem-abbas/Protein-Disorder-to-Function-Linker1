"""
main.py
=======
Entry point for the Protein Disorder-to-Function Linker pipeline.

Accepts either:
  • A UniProt accession ID  (e.g. P04637)  → full annotations fetched from UniProt
  • A raw amino-acid sequence (e.g. MAST…)  → disorder only, no annotations

Usage:
    python main.py                         # interactive prompt
    python main.py P04637                  # UniProt accession
    python main.py P04637 --quiet          # suppress INFO logs
    python main.py P04637 --save-json      # export full results as JSON
    python main.py P04637 --save-csv       # export per-residue data as CSV
    python main.py P04637 --no-plddt       # skip AlphaFold pLDDT fetch
"""

import sys
import os
import re
import json

from uniprot_api  import fetch_protein, build_protein_from_sequence
from disorder_api import get_disorder_scores, fetch_alphafold_plddt
from integrator   import integrate
from visualizer   import plot_disorder, plot_linear_map
from scorer       import Scorer, compute_enrichment_statistics

_ACCESSION_RE = re.compile(
    r'^[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$',
    re.IGNORECASE
)
_AA_RE = re.compile(r'^[ACDEFGHIKLMNPQRSTVWY]+$', re.IGNORECASE)


def _detect_input(user_input: str) -> str:
    """Return 'accession' or 'sequence' based on what the user typed."""
    cleaned = user_input.strip()
    if cleaned.startswith('>'):
        return 'sequence'
    cleaned = cleaned.replace(' ', '').replace('\n', '')
    if _ACCESSION_RE.match(cleaned) and len(cleaned) <= 10:
        return 'accession'
    if _AA_RE.match(cleaned) and len(cleaned) > 10:
        return 'sequence'
    return 'accession'


# ── Pipeline ──────────────────────────────────────────────────────────────────

def run_pipeline(
    user_input: str,
    verbose: bool = True,
    save_json: bool = False,
    save_csv: bool = False,
    fetch_plddt: bool = True,
) -> dict | None:
    """
    Run the full disorder-to-function analysis pipeline.

    Steps:
        1. Detect input type and fetch / build protein data
        2. Compute per-residue disorder scores via IUPred3
        2b. Fetch AlphaFold pLDDT scores (optional)
        3. Integrate disorder with functional annotations
        4. Score the integrated data (DFLS + clusters)
        5. Print structured summary
        6. Save disorder profile plot (PNG)
        7. Save linear protein map (PNG)
        8. Export JSON / CSV (optional)

    Parameters
    ----------
    user_input  : str  – UniProt accession OR raw AA sequence
    verbose     : bool – Print progress logs (default: True)
    save_json   : bool – Write full results to JSON (default: False)
    save_csv    : bool – Write per-residue table to CSV (default: False)
    fetch_plddt : bool – Fetch AlphaFold pLDDT scores (default: True)

    Returns
    -------
    dict with keys: name, gene_name, organism, length, plot_file,
                    linear_map_file, integrated_data, scored
    Returns None if the pipeline failed.
    """
    try:
        input_type = _detect_input(user_input)
        label      = user_input[:10] + '...' if len(user_input) > 10 else user_input

        if verbose:
            print(f"[INFO] Input detected as: {input_type}")
            print(f"[INFO] Running pipeline for: {label}")

        # ── Step 1: Fetch / build protein data ───────────────────────────────
        if verbose:
            print("[INFO] Step 1: Fetching protein data...")
        if input_type == 'accession':
            protein    = fetch_protein(user_input.strip(), verbose=verbose)
            file_label = user_input.strip().upper()
            accession  = file_label
        else:
            sequence_clean = user_input.strip().replace(' ', '').replace('\n', '').upper()
            protein    = build_protein_from_sequence(sequence_clean)
            file_label = f"seq_{len(sequence_clean)}aa"
            accession  = None

        name          = protein["name"]
        gene_name     = protein.get("gene_name", "")
        organism      = protein.get("organism", "")
        sequence      = protein["sequence"]
        length        = protein["length"]
        domains       = protein["domains"]
        motifs        = protein["motifs"]
        binding_sites = protein["binding_sites"]
        ptm_sites     = protein.get("ptm_sites", [])
        mutations     = protein["mutations"]

        if verbose:
            print(f"[INFO] Protein : {name}")
            print(f"[INFO] Gene    : {gene_name}  |  Organism: {organism}")
            print(f"[INFO] Length  : {length} aa  |  "
                  f"PTM sites: {len(ptm_sites)}  |  Mutations: {len(mutations)}")

        # ── Step 2: Compute disorder scores ──────────────────────────────────
        if verbose:
            print("[INFO] Step 2: Computing disorder scores (IUPred3)...")
        disorder_scores = get_disorder_scores(
            sequence, verbose=verbose,
            accession=accession if input_type == "accession" else None,
        )

        # ── Step 2b: AlphaFold pLDDT ─────────────────────────────────────────
        plddt_scores = None
        if fetch_plddt and accession:
            if verbose:
                print("[INFO] Step 2b: Fetching AlphaFold pLDDT scores...")
            plddt_scores = fetch_alphafold_plddt(accession, verbose=verbose)

        # ── Step 3: Integrate annotations ────────────────────────────────────
        if verbose:
            print("[INFO] Step 3: Integrating annotations...")
        residues = integrate(
            sequence, disorder_scores,
            domains, motifs, binding_sites, mutations,
            ptm_sites=ptm_sites,
            plddt_scores=plddt_scores,
            verbose=verbose,
        )

        # ── Step 4: Score ─────────────────────────────────────────────────────
        if verbose:
            print("[INFO] Step 4: Scoring disorder-function linkages...")
        scorer = Scorer()
        scored = scorer.score_residues(residues)

        # ── Step 4b: Statistical enrichment test ────────────────────────────
        if verbose:
            print("[INFO] Step 4b: Running Fisher's exact test for IDR enrichment...")
        enrichment = compute_enrichment_statistics(residues, threshold=0.5)
        if verbose:
            ve = enrichment["variant_enrichment"]
            pe = enrichment["ptm_enrichment"]
            if ve.get("p_value") is not None:
                pv_s = "p < 0.001" if ve["p_value"] < 0.001 else f"p = {ve['p_value']:.5f}"
                print(f"[INFO] Variant enrichment in IDR: OR={ve['odds_ratio']}, "
                      f"{pv_s} {ve['significance']}")
            if pe.get("p_value") is not None:
                pp_s = "p < 0.001" if pe["p_value"] < 0.001 else f"p = {pe['p_value']:.5f}"
                print(f"[INFO] PTM enrichment in IDR:     OR={pe['odds_ratio']}, "
                      f"{pp_s} {pe['significance']}")

        # ── Step 5: Print summary ─────────────────────────────────────────────
        _print_summary(scored["summary"], name, gene_name, organism, sequence, verbose, enrichment=enrichment)

        # ── Step 6: Disorder profile plot ─────────────────────────────────────
        os.makedirs("outputs", exist_ok=True)
        plot_file   = os.path.join("outputs", f"{file_label}_plot.png")
        linear_file = os.path.join("outputs", f"{file_label}_linear_map.png")

        if verbose:
            print("[INFO] Step 5: Generating disorder profile plot...")
        plot_disorder(
            residues,
            output_path=plot_file,
            protein_name=name,
            clusters=scored.get("clusters"),
        )

        # ── Step 7: Linear map ────────────────────────────────────────────────
        if verbose:
            print("[INFO] Step 6: Generating linear protein map...")
        plot_linear_map(residues, output_path=linear_file, protein_name=name)

        # ── Step 8: Export ────────────────────────────────────────────────────
        result = {
            "name":            name,
            "gene_name":       gene_name,
            "organism":        organism,
            "accession":       accession or file_label,
            "length":          length,
            "plot_file":       plot_file,
            "linear_map_file": linear_file,
            "integrated_data": residues,
            "scored":          scored,
            "enrichment":      enrichment,
        }

        if save_json:
            _export_json(result, file_label, verbose)
        if save_csv:
            _export_csv(residues, file_label, verbose)

        return result

    except Exception as e:
        print(f"[ERROR] {e}")
        import traceback; traceback.print_exc()
        return None


# ── Summary printer ───────────────────────────────────────────────────────────

def _print_summary(
    summary: dict, protein_name: str, gene_name: str,
    organism: str, sequence: str, verbose: bool,
    enrichment: dict | None = None,
) -> None:
    if not verbose:
        return

    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
        analysis = ProteinAnalysis(sequence.upper().replace('*', ''))
        mw   = analysis.molecular_weight()
        pi   = analysis.isoelectric_point()
        props = (f"  Molecular weight           : {mw:>10,.1f} Da\n"
                 f"  Isoelectric point (pI)     : {pi:>10.2f}")
    except Exception:
        props = "  Protein properties         : unavailable"

    clusters = summary.get("n_variant_dense_windows", summary.get("n_clusters", 0))

    print()
    print("━" * 60)
    print(f"  DISORDER-FUNCTION SUMMARY  │  {protein_name}")
    if gene_name:
        print(f"  Gene: {gene_name}  │  Organism: {organism}")
    print("━" * 60)
    print(props)
    print(f"  Disordered residues (>=0.5)  : {summary.get('n_disordered', 0)}"
          f"  ({summary.get('pct_disordered', 0):.1f}%)")
    print(f"  UniProt variant-annotated IDR residues : {summary.get('n_idr_mutation_residues', 0)}")
    print(f"  Functional sites in IDRs               : {summary.get('n_functional_in_idr', 0)}")
    print(f"  PTM sites in IDRs                      : {summary.get('n_ptm_in_idr', 0)}")
    print(f"  Variant-dense annotation windows       : {clusters}")
    if summary.get("n_concordant_idr", 0) > 0:
        print(f"  IUPred3+AlphaFold agree      : {summary['n_concordant_idr']} residues")
    if summary.get('top_idr_mutation_region'):
        s, e = summary['top_idr_mutation_region']
        print(f"  Largest IDR annotation-dense region    : residues {s}–{e}")
    print("  Mutation source              : UniProt (Natural variant + Mutagenesis)")
    print("  NOTE: Somatic mutations (COSMIC) and population variants (gnomAD)")
    print("        are NOT included in this analysis.")
    if enrichment and verbose:
        ve = enrichment.get("variant_enrichment", {})
        pe = enrichment.get("ptm_enrichment", {})
        print("━" * 60)
        print("  STATISTICAL ENRICHMENT  (Fisher's exact test, two-sided)")
        print("━" * 60)
        if ve.get("p_value") is not None:
            _pv = ve['p_value']
            _pv_str = 'p < 0.001' if _pv < 0.001 else f'p = {_pv:.5f}'
            print(f"  UniProt variants in IDRs : OR={ve['odds_ratio']:<8} {_pv_str:<14} {ve['significance']}")
            print(f"                      → {ve['interpretation']}")
        if pe.get("p_value") is not None:
            _pp = pe['p_value']
            _pp_str = 'p < 0.001' if _pp < 0.001 else f'p = {_pp:.5f}'
            print(f"  PTM sites in IDRs : OR={pe['odds_ratio']:<8} {_pp_str:<14} {pe['significance']}")
            print(f"                      → {pe['interpretation']}")
        print("  ⚠ DFLS weights are heuristic (not benchmark-validated).")
    print("━" * 60)
    print()


# ── Exporters ─────────────────────────────────────────────────────────────────

def _export_json(result: dict, file_label: str, verbose: bool) -> None:
    """Write full pipeline results to JSON (serializes residue list)."""
    out_path = os.path.join("outputs", f"{file_label}_results.json")
    exportable = {k: v for k, v in result.items() if k not in ("integrated_data",)}
    exportable["residues"] = result["integrated_data"]
    with open(out_path, "w") as f:
        json.dump(exportable, f, indent=2, default=str)
    if verbose:
        print(f"[INFO] JSON results saved → {out_path}")


def _export_csv(residues: list[dict], file_label: str, verbose: bool) -> None:
    """Write per-residue table to CSV."""
    import csv
    out_path = os.path.join("outputs", f"{file_label}_residues.csv")
    fieldnames = ["position", "aa", "disorder", "plddt", "functional", "ptm", "mutation"]
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in residues:
            writer.writerow({
                "position":   r["position"],
                "aa":         r["aa"],
                "disorder":   r["disorder"],
                "plddt":      r.get("plddt", ""),
                "functional": "; ".join(r["functional"]),
                "ptm":        "; ".join(r.get("ptm", [])),
                "mutation":   "; ".join(r["mutation"]),
            })
    if verbose:
        print(f"[INFO] CSV residues saved  → {out_path}")


# ── Entry point ───────────────────────────────────────────────────────────────

if __name__ == "__main__":
    cli_args    = [a for a in sys.argv[1:] if not a.startswith('--')]
    quiet       = "--quiet"     in sys.argv
    save_json   = "--save-json" in sys.argv
    save_csv    = "--save-csv"  in sys.argv
    no_plddt    = "--no-plddt"  in sys.argv

    if cli_args:
        user_input = cli_args[0]
    else:
        print("Enter a UniProt accession ID  (e.g. P04637)")
        print("  OR a raw amino-acid sequence (e.g. MAST...)")
        user_input = input("→ ").strip()

    if not user_input:
        print("[ERROR] No input provided.")
        sys.exit(1)

    run_pipeline(
        user_input,
        verbose=not quiet,
        save_json=save_json,
        save_csv=save_csv,
        fetch_plddt=not no_plddt,
    )
