"""
disorder_api.py
===============
Fetches per-residue disorder scores from the IUPred3 REST API.

IUPred3 API (working endpoint discovered via testing):
  GET https://iupred3.elte.hu/iupred3/{type}/{accession}
  → Requires a valid UniProt accession (not raw sequence)
  → Returns plain text with 4 columns: POS  AA  IUPRED_SCORE  EXP_DIS

For raw sequences (no accession), falls back to mock scores.

Also provides:
  - fetch_alphafold_plddt(accession) → list[float] in [0,1] (disorder proxy)
    pLDDT is normalized: (100 - pLDDT) / 100  so high confidence = low disorder

Usage:
    from disorder_api import get_disorder_scores, fetch_alphafold_plddt
    scores = get_disorder_scores("MAST...", accession="P04637")
    plddt  = fetch_alphafold_plddt("P04637")
"""

import random
import requests

IUPRED3_BASE  = "https://iupred3.elte.hu/iupred3"
ALPHAFOLD_API = "https://alphafold.ebi.ac.uk/api/prediction"


# ── Main public functions ─────────────────────────────────────────────────────

def get_disorder_scores(
    sequence: str,
    pred_type: str = "long",
    verbose: bool = True,
    accession: str | None = None,
) -> list[float]:
    """
    Return per-residue disorder scores for a protein sequence via IUPred3.

    IUPred3 requires a UniProt accession (not a raw sequence) for its REST API.
    If `accession` is provided, real IUPred3 scores are fetched.
    Otherwise, falls back to mock scores.

    Parameters
    ----------
    sequence  : str       – Amino acid sequence (single-letter, uppercase)
    pred_type : str       – 'long' (default), 'short', or 'glob'
    verbose   : bool      – Print INFO/WARNING messages (default: True)
    accession : str|None  – UniProt accession to query IUPred3 (e.g. 'P04637')

    Returns
    -------
    list[float] – Scores in [0.0, 1.0], always same length as sequence
    """
    sequence = sequence.strip().upper()
    if not sequence:
        raise ValueError("Sequence is empty.")

    if accession:
        try:
            scores = _call_iupred3_by_accession(accession, pred_type)
            _validate_length(scores, sequence)
            if verbose:
                print(f"[INFO] IUPred3 scores fetched for {accession} "
                      f"(length={len(scores)})")
            return scores
        except Exception as exc:
            if verbose:
                print(f"[WARNING] IUPred3 unavailable — reason: {exc}")

    if verbose:
        if not accession:
            print("[INFO] No accession — using mock disorder scores (raw sequence mode)")
        else:
            print("[WARNING] Using mock disorder scores (seeded fallback)")
    return mock_disorder(sequence)


def fetch_alphafold_plddt(accession: str, verbose: bool = True) -> list[float] | None:
    """
    Fetch per-residue AlphaFold pLDDT confidence scores for a UniProt accession.

    pLDDT is on a 0–100 scale (higher = more confident / structured).
    This normalizes it to a disorder-like scale [0.0, 1.0]:
        disorder_proxy = (100 - pLDDT) / 100
    So:  pLDDT 90  →  0.10 (structured)
         pLDDT 50  →  0.50 (uncertain)
         pLDDT 20  →  0.80 (likely disordered)

    Returns None if AlphaFold has no entry for this accession.

    Parameters
    ----------
    accession : str  – UniProt accession (e.g. "P04637")
    verbose   : bool – Print progress messages

    Returns
    -------
    list[float] in [0.0, 1.0] or None if unavailable
    """
    accession = accession.strip().upper()
    try:
        # Step 1: get metadata to locate the PDB URL
        meta_url = f"{ALPHAFOLD_API}/{accession}"
        resp = requests.get(meta_url, headers={"Accept": "application/json"}, timeout=30)
        if not resp.ok:
            if verbose:
                print(f"[INFO] AlphaFold: no entry for {accession} (HTTP {resp.status_code})")
            return None
        data = resp.json()
        if not data:
            return None

        pdb_url = data[0].get("pdbUrl")
        if not pdb_url:
            return None

        # Step 2: download the PDB file
        if verbose:
            print(f"[INFO] Fetching AlphaFold structure for {accession}...")
        pdb_resp = requests.get(pdb_url, timeout=60)
        if not pdb_resp.ok:
            return None

        # Step 3: parse pLDDT from the B-factor column (Biopython)
        plddt_raw = _parse_plddt_from_pdb(pdb_resp.text)
        if not plddt_raw:
            return None

        # Step 4: normalize to disorder-like scale
        normalized = [round((100.0 - v) / 100.0, 4) for v in plddt_raw]
        if verbose:
            print(f"[INFO] AlphaFold pLDDT loaded ({len(normalized)} residues)")
        return normalized

    except Exception as exc:
        if verbose:
            print(f"[WARNING] AlphaFold pLDDT unavailable: {exc}")
        return None


# ── IUPred3 API ───────────────────────────────────────────────────────────────

def _call_iupred3_by_accession(accession: str, pred_type: str) -> list[float]:
    """
    Fetch IUPred3 disorder scores for a UniProt accession.

    Endpoint: GET https://iupred3.elte.hu/iupred3/{pred_type}/{accession}
    Response: plain text, 4 columns — POS  AA  IUPRED_SCORE  EXP_DIS
    Comment lines start with '#'.
    """
    url  = f"{IUPRED3_BASE}/{pred_type}/{accession}"
    resp = requests.get(url, timeout=30)
    if not resp.ok:
        raise RuntimeError(
            f"IUPred3 returned HTTP {resp.status_code} for {accession}"
        )
    # Detect error messages embedded in 200 responses
    if "not valid IUPred type" in resp.text or "not found" in resp.text.lower():
        raise RuntimeError(f"IUPred3 rejected request: {resp.text[:120].strip()}")
    scores = _parse_text_response(resp.text)
    if not scores:
        raise RuntimeError("IUPred3 response parsed to empty list.")
    return scores


# ── AlphaFold PDB parser ──────────────────────────────────────────────────────

def _parse_plddt_from_pdb(pdb_text: str) -> list[float]:
    """
    Extract per-residue pLDDT scores from an AlphaFold PDB file.
    In AlphaFold PDB files, pLDDT is stored in the B-factor column of CA atoms.
    Uses Biopython's PDBParser for robust parsing.
    """
    try:
        import io
        from Bio.PDB import PDBParser

        parser   = PDBParser(QUIET=True)
        structure = parser.get_structure("AF", io.StringIO(pdb_text))

        plddt = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if residue.id[0] != " ":
                        continue   # skip HETATMs
                    if "CA" in residue:
                        plddt.append(residue["CA"].get_bfactor())
            break  # first model only

        return plddt

    except Exception:
        # Fallback: parse ATOM lines directly without Biopython
        plddt = {}
        for line in pdb_text.splitlines():
            if not line.startswith("ATOM"):
                continue
            if line[12:16].strip() != "CA":
                continue
            try:
                res_seq = int(line[22:26].strip())
                bfactor = float(line[60:66].strip())
                plddt[res_seq] = bfactor
            except (ValueError, IndexError):
                continue
        return [plddt[k] for k in sorted(plddt)] if plddt else []


# ── Text response parser ──────────────────────────────────────────────────────

def _parse_text_response(text: str) -> list[float]:
    """
    Parse plain-text IUPred3 output into a list of disorder scores.

    IUPred3 returns 4 columns: POS  AA  IUPRED_SCORE  EXP_DIS
    IUPred2A returned 3 columns: POS  AA  SCORE
    Both are handled — we always take column index 2 (0-based).
    Lines starting with '#' or empty lines are skipped.
    HTML tags are stripped (IUPred3 wraps output in <pre> tags).
    """
    import re
    # Strip HTML tags (IUPred3 wraps in <pre>...</pre>)
    text = re.sub(r'<[^>]+>', '', text)

    scores = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        try:
            # Column 0 = position (int), column 1 = AA, column 2 = disorder score
            int(parts[0])   # sanity check: first col must be a number
            scores.append(float(parts[2]))
        except ValueError:
            continue
    return scores


# ── Validation ────────────────────────────────────────────────────────────────

def _validate_length(scores: list[float], sequence: str) -> None:
    """Raise ValueError if score count doesn't match sequence length."""
    if len(scores) != len(sequence):
        raise ValueError(
            f"Disorder length mismatch: expected {len(sequence)}, got {len(scores)}"
        )


# ── Fallback mock ─────────────────────────────────────────────────────────────

def mock_disorder(sequence: str) -> list[float]:
    """
    Return reproducible random disorder scores between 0.3 and 0.7 per residue.
    Used as a fallback when the API is unavailable.
    Seeded with 42 so output is deterministic across runs.
    """
    random.seed(42)
    return [round(random.uniform(0.3, 0.7), 4) for _ in sequence]
