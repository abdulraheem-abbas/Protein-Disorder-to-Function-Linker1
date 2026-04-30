"""
uniprot_api.py
==============
Fetches protein data from the UniProt REST API for a given accession ID.
Also provides build_protein_from_sequence() for raw amino-acid input.

New in this version:
  - Caches API responses to data/{accession}.json (avoids re-fetching)
  - Extracts gene name, organism, and PTM sites as a separate layer
  - PTM sites (phosphorylation, glycosylation, ubiquitination, etc.) are
    returned separately from binding/active sites

Returns a clean dictionary:
    {
        "name":          str,
        "gene_name":     str,
        "organism":      str,
        "sequence":      str,
        "length":        int,
        "domains":       [(start, end, name), ...],
        "motifs":        [(start, end, name), ...],
        "binding_sites": [(position, description), ...],
        "ptm_sites":     [(position, description), ...],
        "mutations":     [(position, description), ...]
    }
"""

import json
import os
import requests

# ── Constants ─────────────────────────────────────────────────────────────────

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"
CACHE_DIR   = "data"

FIELDS = ",".join([
    "accession",
    "protein_name",
    "gene_names",
    "organism_name",
    "sequence",
    "ft_domain",
    "ft_region",
    "ft_motif",
    "ft_repeat",
    "ft_compbias",
    "ft_binding",
    "ft_act_site",
    "ft_mod_res",
    "ft_carbohyd",
    "ft_lipid",
    "ft_crosslnk",
    "ft_variant",
    "ft_mutagen",
])

# Feature type → output bucket
DOMAIN_TYPES   = {"Domain", "Region"}
MOTIF_TYPES    = {"Motif", "Repeat", "Compositional bias"}
BINDING_TYPES  = {"Binding site", "Active site"}
PTM_TYPES      = {"Modified residue", "Glycosylation", "Lipidation", "Cross-link",
                   "Carbohyd", "Lipid"}
MUTATION_TYPES = {"Natural variant", "Mutagenesis"}


# ── Main function ─────────────────────────────────────────────────────────────

def fetch_protein(accession: str, verbose: bool = True) -> dict:
    """
    Fetch and parse a UniProt entry into a clean dictionary.
    Caches the raw JSON to data/{accession}.json to avoid re-fetching.

    Parameters
    ----------
    accession : str  – UniProt accession e.g. "P04637"
    verbose   : bool – Print progress logs (default: True)

    Returns
    -------
    dict with keys: name, gene_name, organism, sequence, length,
                    domains, motifs, binding_sites, ptm_sites, mutations

    Raises
    ------
    ValueError – accession not found, network error, or empty sequence
    """
    accession = accession.strip().upper()
    raw = _fetch_raw(accession, verbose=verbose)

    sequence = raw.get("sequence", {}).get("value", "")
    if not sequence:
        raise ValueError(f"No sequence found for {accession}")

    features = raw.get("features", [])

    if verbose:
        print(f"[INFO] Loaded protein {accession} (length={len(sequence)})")

    return {
        "name":          _extract_name(raw),
        "gene_name":     _extract_gene(raw),
        "organism":      _extract_organism(raw),
        "sequence":      sequence,
        "length":        len(sequence),
        "domains":       _extract_domains(features),
        "motifs":        _extract_motifs(features),
        "binding_sites": _extract_binding_sites(features),
        "ptm_sites":     _extract_ptm_sites(features),
        "mutations":     _extract_mutations(features),
    }


def build_protein_from_sequence(raw_input: str, name: str = "User-provided sequence") -> dict:
    """
    Build a protein dict from a raw amino-acid sequence or FASTA string.
    No network call is made; annotation lists are all empty.

    Parameters
    ----------
    raw_input : str – FASTA block OR bare amino-acid string
    name      : str – fallback display name for bare sequences

    Returns
    -------
    dict with the same shape as fetch_protein()

    Raises
    ------
    ValueError – if the sequence is empty or contains non-amino-acid characters
    """
    from io import StringIO
    from Bio import SeqIO
    from Bio.Seq import Seq

    raw_input = raw_input.strip()
    if not raw_input:
        raise ValueError("Input is empty.")

    if raw_input.startswith(">"):
        record  = SeqIO.read(StringIO(raw_input), "fasta")
        seq_str = str(record.seq).upper().replace(" ", "").replace("\n", "")
        name    = record.description if record.description else name
    else:
        seq_str = raw_input.upper().replace(" ", "").replace("\n", "")

    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    invalid  = set(seq_str) - valid_aa
    if invalid:
        raise ValueError(
            f"Sequence contains invalid characters: {', '.join(sorted(invalid))}. "
            "Only standard single-letter amino-acid codes are accepted."
        )
    if not seq_str:
        raise ValueError("Sequence is empty after parsing.")

    return {
        "name":          name,
        "gene_name":     "",
        "organism":      "",
        "sequence":      str(Seq(seq_str)),
        "length":        len(seq_str),
        "domains":       [],
        "motifs":        [],
        "binding_sites": [],
        "ptm_sites":     [],
        "mutations":     [],
    }


# ── HTTP + caching ────────────────────────────────────────────────────────────

def _fetch_raw(accession: str, verbose: bool = True) -> dict:
    """GET the UniProt JSON entry, using disk cache if available."""
    os.makedirs(CACHE_DIR, exist_ok=True)
    cache_path = os.path.join(CACHE_DIR, f"{accession}.json")

    # Load from cache
    if os.path.exists(cache_path):
        if verbose:
            print(f"[INFO] Loading {accession} from cache ({cache_path})")
        with open(cache_path, "r") as f:
            return json.load(f)

    # Fetch from UniProt
    url = f"{UNIPROT_API}/{accession}"
    try:
        resp = requests.get(
            url, params={"fields": FIELDS},
            headers={"Accept": "application/json"}, timeout=30
        )
    except requests.exceptions.RequestException as exc:
        raise ValueError(f"Failed to fetch data for {accession}: {exc}") from exc

    if resp.status_code == 404:
        raise ValueError(f"UniProt accession not found: '{accession}'")
    if not resp.ok:
        raise ValueError(f"Failed to fetch data for {accession}: HTTP {resp.status_code}")

    raw = resp.json()

    # Save to cache
    with open(cache_path, "w") as f:
        json.dump(raw, f)
    if verbose:
        print(f"[INFO] Cached {accession} → {cache_path}")

    return raw


# ── Name / gene / organism extractors ────────────────────────────────────────

def _extract_name(raw: dict) -> str:
    """Extract the recommended protein full name, or fall back gracefully."""
    try:
        return raw["proteinDescription"]["recommendedName"]["fullName"]["value"]
    except KeyError:
        try:
            return raw["proteinDescription"]["submissionNames"][0]["fullName"]["value"]
        except (KeyError, IndexError):
            return "Unknown protein"


def _extract_gene(raw: dict) -> str:
    """Extract the primary gene name."""
    try:
        genes = raw.get("genes", [])
        if genes:
            return genes[0].get("geneName", {}).get("value", "")
    except Exception:
        pass
    return ""


def _extract_organism(raw: dict) -> str:
    """Extract the organism scientific name."""
    try:
        return raw["organism"]["scientificName"]
    except (KeyError, TypeError):
        return ""


# ── Feature extractors ────────────────────────────────────────────────────────

def _location(feat: dict) -> tuple[int | None, int | None]:
    """Return (start, end) 1-indexed positions from a feature dict."""
    loc   = feat.get("location", {})
    start = loc.get("start", {}).get("value")
    end   = loc.get("end",   {}).get("value")
    return start, end


def _extract_domains(features: list[dict]) -> list[tuple]:
    """Return [(start, end, name)] for Domain and Region annotations."""
    result = []
    for feat in features:
        if feat.get("type") not in DOMAIN_TYPES:
            continue
        start, end = _location(feat)
        name = feat.get("description", feat.get("type", ""))
        if start and end:
            result.append((start, end, name))
    return result


def _extract_motifs(features: list[dict]) -> list[tuple]:
    """Return [(start, end, name)] for Motif, Repeat, and Compositional bias."""
    result = []
    for feat in features:
        if feat.get("type") not in MOTIF_TYPES:
            continue
        start, end = _location(feat)
        name = feat.get("description", feat.get("type", ""))
        if start and end:
            result.append((start, end, name))
    return result


def _extract_binding_sites(features: list[dict]) -> list[tuple]:
    """Return [(position, description)] for binding sites and active sites."""
    result = []
    for feat in features:
        if feat.get("type") not in BINDING_TYPES:
            continue
        start, _ = _location(feat)
        description = feat.get("description", feat.get("type", ""))
        ligand = feat.get("ligand", {})
        if ligand and ligand.get("name"):
            description = f"{description} [{ligand['name']}]".strip(" []")
        if start:
            result.append((start, description))
    return result


def _extract_ptm_sites(features: list[dict]) -> list[tuple]:
    """
    Return [(position, description)] for PTM annotations:
    phosphorylation, glycosylation, ubiquitination, acetylation, etc.

    These are structurally separate from binding sites because IDR-enriched
    PTMs are a key regulatory mechanism worth analyzing independently.
    """
    result = []
    for feat in features:
        if feat.get("type") not in PTM_TYPES:
            continue
        start, _ = _location(feat)
        description = feat.get("description", feat.get("type", "PTM"))
        if start:
            result.append((start, description))
    return result


def _extract_mutations(features: list[dict]) -> list[tuple]:
    """
    Return [(position, description)] for mutation annotations from UniProt.

    DATA SOURCE: UniProt REST API only.
    Included feature types:
      - 'Natural variant'  : germline variants, SNPs, and disease-associated
                             substitutions curated from UniProt/ClinVar/OMIM.
      - 'Mutagenesis'      : experimentally introduced point mutations with
                             documented functional consequences.

    Filtering applied:
      - Only features with a valid start position are included.
      - Positions are deduplicated: if multiple annotations exist at the same
        residue, only the first (as ordered in the UniProt response) is kept.
      - Results are sorted by position (ascending).

    NOT included (out of scope for this tool):
      - Somatic mutations from COSMIC or TCGA
      - Population-level variants from gnomAD or dbSNP
      - Indels, frameshifts, or splicing variants
    """
    seen = set()
    result = []
    for feat in features:
        if feat.get("type") not in MUTATION_TYPES:
            continue
        start, _ = _location(feat)
        if not start or start in seen:
            continue
        seen.add(start)
        description = feat.get("description", "") or "Variant"
        result.append((start, description))
    return sorted(result, key=lambda x: x[0])
