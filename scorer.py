"""
scorer.py
=========
Scores and ranks disorder-function linkages produced by the Integrator.

Each linked functional site is assigned a composite Disorder-Function
Linkage Score (DFLS) in [0.0, 1.0] based on:

  Component              Weight  Rationale
  ─────────────────────  ──────  ──────────────────────────────────────────
  Local disorder score    0.40   How disordered the exact site residue is
  IDR mean score          0.25   Quality of the surrounding disordered region
  Overlap fraction        0.20   How much of the feature lies in the IDR
  Disease flag            0.15   Disease-linked variants get a boost

New in this version:
  - detect_variant_dense_windows() — sliding window mutation density analysis
  - PTM enrichment analysis (IDR-enriched PTMs)
  - pLDDT concordance check (IUPred3 vs AlphaFold agreement)

Mutation data source transparency:
  Variants come exclusively from the UniProt REST API (fields: ft_variant, ft_mutagen).
  These include:
    - 'Natural variant' : germline SNPs and disease-associated variants from UniProt/ClinVar
    - 'Mutagenesis'     : experimentally introduced mutations with functional evidence
  Filtering applied:
    - Duplicate positions are deduplicated (first annotation kept per residue)
    - Only variants with a valid start position are included
  NOT included: somatic mutations (COSMIC), population variants (gnomAD).
"""

from __future__ import annotations
from typing import Any


# ── Score weights ─────────────────────────────────────────────────────────────

_W_LOCAL_SCORE = 0.40
_W_IDR_MEAN    = 0.25
_W_OVERLAP     = 0.20
_W_DISEASE     = 0.15


# ── Scorer ────────────────────────────────────────────────────────────────────

class Scorer:
    """
    Scores disorder-function linkages from Integrator output.

    Core method used by the pipeline: score_residues()
    """

    def score_residues(
        self,
        residues: list[dict],
        threshold: float = 0.5,
    ) -> dict[str, Any]:
        """
        Compute a comprehensive disorder-function summary from per-residue data.

        Parameters
        ----------
        residues  : list[dict] – one dict per residue from integrator.integrate()
        threshold : float      – disorder score cutoff for IDR classification

        Returns
        -------
        dict with keys:
            summary         – high-level counts and top region
            hotspots        – disordered residues with mutations
            disordered      – all disordered residues
            clusters        – mutation clusters from sliding window
            ptm_in_idr      – PTM sites in disordered regions
            concordant_idr  – residues where IUPred3 & AlphaFold agree on disorder
        """
        disordered           = [r for r in residues if r["disorder"] >= threshold]
        # "IDR mutation cluster residues": disordered residues that carry a UniProt
        # variant (natural variant or mutagenesis) — NOT the same as cancer hotspots
        idr_mut_residues     = [r for r in disordered if r["mutation"]]
        functional_idr       = [r for r in disordered if r["functional"]]
        ptm_in_idr           = [r for r in disordered if r.get("ptm")]

        # pLDDT concordance: both predictors agree the residue is disordered
        concordant_idr = [
            r for r in disordered
            if r.get("plddt") is not None and r["plddt"] >= threshold
        ]

        top_cluster_region = self._largest_idr_mutation_region(idr_mut_residues)
        clusters           = self.detect_variant_dense_windows(residues, threshold=threshold)

        summary = {
            "n_disordered":              len(disordered),
            "pct_disordered":            round(100 * len(disordered) / len(residues), 1) if residues else 0,
            # Kept for backward compat but labelled clearly:
            "n_hotspots":                len(idr_mut_residues),   # = n_idr_mutation_residues
            "n_idr_mutation_residues":   len(idr_mut_residues),
            "n_mutations_in_idr":        len(idr_mut_residues),
            "n_functional_in_idr":       len(functional_idr),
            "n_ptm_in_idr":              len(ptm_in_idr),
            "n_concordant_idr":          len(concordant_idr),
            "n_variant_dense_windows":                len(clusters),
            "top_hotspot_region":        top_cluster_region,   # kept key name for compat
            "top_idr_mutation_region":   top_cluster_region,
            "mutation_source":           "UniProt REST API (Natural variant + Mutagenesis)",
        }

        return {
            "summary":            summary,
            "idr_mutation_residues": idr_mut_residues,
            "hotspots":           idr_mut_residues,   # backward compat alias
            "disordered":         disordered,
            "clusters":           clusters,
            "ptm_in_idr":         ptm_in_idr,
            "concordant_idr":     concordant_idr,
        }

    # ── Sliding window mutation cluster detection ─────────────────────────────

    @staticmethod
    def detect_variant_dense_windows(
        residues: list[dict],
        window: int = 15,
        min_mutations: int = 3,
        threshold: float = 0.5,
        top_n: int = 5,
    ) -> list[dict]:
        """
        Identify the top-N highest-density UniProt variant annotation windows.

        ALGORITHM (fixed-size, non-overlapping top-N):
          1. Slide a window of exactly `window` residues along the sequence.
          2. Count UniProt variant/mutagenesis annotations in each window.
          3. Rank all windows by annotation count (descending).
          4. Greedily select the top-N non-overlapping windows with
             annotation count >= min_mutations.

        This approach avoids merging adjacent dense windows into a single
        giant span (e.g. residues 1–393 for TP53), which is scientifically
        misleading. Each reported window is a fixed-size local region.

        IMPORTANT — what this is NOT:
          - These are NOT somatic cancer mutation hotspots (COSMIC/TCGA).
          - These are NOT recurrence-frequency peaks.
          - They reflect UniProt annotation density only and should be
            treated as hypothesis-generating regions, not validated hotspots.

        Parameters
        ----------
        residues      : list[dict] – per-residue data from integrator
        window        : int        – sliding window width in residues (default: 15)
        min_mutations : int        – minimum annotated positions in window (default: 3)
        threshold     : float      – IDR disorder threshold (default: 0.5)
        top_n         : int        – maximum number of windows to return (default: 5)

        Returns
        -------
        list[dict] with keys:
            start, end, n_annotations, n_disordered, is_idr_window,
            annotation_density, positions
            (n_annotations = count of UniProt variant/mutagenesis positions in window)
        """
        if not residues or len(residues) < window:
            return []

        n           = len(residues)
        pos_to_res  = {r["position"]: r for r in residues}

        # ── Score every window ─────────────────────────────────────────────────
        scored_windows = []
        for i in range(n - window + 1):
            win_res  = residues[i : i + window]
            n_annot  = sum(1 for r in win_res if r["mutation"])
            if n_annot < min_mutations:
                continue
            n_dis    = sum(1 for r in win_res if r["disorder"] >= threshold)
            is_idr   = (n_dis / len(win_res)) >= 0.5
            scored_windows.append((n_annot, i, win_res))

        if not scored_windows:
            return []

        # ── Greedy top-N non-overlapping selection ─────────────────────────────
        scored_windows.sort(key=lambda x: x[0], reverse=True)  # rank by density
        selected: list[tuple[int, int]] = []   # (start_idx, end_idx)
        result   = []

        for n_annot, i, win_res in scored_windows:
            if len(result) >= top_n:
                break
            end_i = i + window - 1
            # Skip if overlaps any already-selected window
            if any(not (end_i < s or i > e) for s, e in selected):
                continue

            selected.append((i, end_i))
            start_pos = win_res[0]["position"]
            end_pos   = win_res[-1]["position"]
            n_dis     = sum(1 for r in win_res if r["disorder"] >= threshold)
            is_idr    = (n_dis / len(win_res)) >= 0.5
            annot_pos = [r["position"] for r in win_res if r["mutation"]]

            result.append({
                "start":               start_pos,
                "end":                 end_pos,
                "n_annotations":       n_annot,
                "n_mutations":         n_annot,       # backward compat alias
                "n_disordered":        n_dis,
                "is_idr_window":       is_idr,
                "is_idr_cluster":      is_idr,        # backward compat alias
                "annotation_density":  round(n_annot / window, 3),
                "positions":           annot_pos,
                "window_size":         window,
                "note": (
                    "UniProt annotation density window — NOT a somatic cancer hotspot. "
                    "Treat as hypothesis-generating only."
                ),
            })

        # Return sorted by genomic position for display
        result.sort(key=lambda x: x["start"])
        return result


    # ── Legacy score() method (kept for compatibility) ────────────────────────

    def score(self, integrated: dict[str, Any]) -> dict[str, Any]:
        scored_sites    = self._score_sites(integrated.get("linked_sites", []))
        scored_domains  = self._score_domains(integrated.get("linked_domains", []))
        scored_variants = self._score_variants(integrated.get("linked_variants", []))

        return {
            "accession":       integrated.get("accession", ""),
            "name":            integrated.get("name", ""),
            "scored_sites":    scored_sites,
            "scored_domains":  scored_domains,
            "scored_variants": scored_variants,
            "summary":         self._summary(scored_sites, scored_domains, scored_variants),
        }

    # ── Site / domain / variant scoring ──────────────────────────────────────

    def _score_sites(self, sites: list[dict]) -> list[dict]:
        scored = []
        for site in sites:
            local    = site.get("local_score") or site.get("idr_mean_score") or 0.0
            idr_mean = site.get("idr_mean_score") or 0.0
            overlap  = site.get("overlap_fraction") or 1.0
            dfls = (
                _W_LOCAL_SCORE * local + _W_IDR_MEAN * idr_mean + _W_OVERLAP * overlap
            ) / (_W_LOCAL_SCORE + _W_IDR_MEAN + _W_OVERLAP)
            scored.append({**site, "dfls": round(dfls, 4), "score_tier": self._tier(dfls)})
        return sorted(scored, key=lambda x: x["dfls"], reverse=True)

    def _score_domains(self, domains: list[dict]) -> list[dict]:
        scored = []
        for dom in domains:
            df   = dom.get("disorder_fraction", 0.0)
            scored.append({**dom, "dfls": round(df, 4), "score_tier": self._tier(df)})
        return sorted(scored, key=lambda x: x["dfls"], reverse=True)

    def _score_variants(self, variants: list[dict]) -> list[dict]:
        scored = []
        for var in variants:
            local         = var.get("local_score") or var.get("idr_mean_score") or 0.0
            idr_mean      = var.get("idr_mean_score") or 0.0
            disease_boost = 1.0 if var.get("disease_associated") else 0.0
            dfls = (
                _W_LOCAL_SCORE * local + _W_IDR_MEAN * idr_mean + _W_DISEASE * disease_boost
            ) / (_W_LOCAL_SCORE + _W_IDR_MEAN + _W_DISEASE)
            scored.append({**var, "dfls": round(dfls, 4), "score_tier": self._tier(dfls)})
        return sorted(scored, key=lambda x: x["dfls"], reverse=True)

    @staticmethod
    def _summary(sites, domains, variants) -> dict:
        return {
            "n_scored_sites":               len(sites),
            "n_high_confidence_sites":      len([s for s in sites if s["score_tier"] == "high"]),
            "n_scored_domains":             len(domains),
            "n_high_confidence_domains":    len([d for d in domains if d["score_tier"] == "high"]),
            "n_scored_variants":            len(variants),
            "n_disease_variants_in_idr":    len([v for v in variants if v.get("disease_associated")]),
        }

    # ── IDR mutation region finder ────────────────────────────────────────────

    @staticmethod
    def _largest_idr_mutation_region(
        idr_mut_residues: list[dict],
        gap: int = 5,
    ) -> tuple[int, int] | None:
        """
        Find the largest contiguous span of IDR residues carrying UniProt variants.
        (gap tolerance = merge spans separated by <= gap residues)
        """
        if not idr_mut_residues:
            return None

        positions = sorted(r["position"] for r in idr_mut_residues)
        best  = (positions[0], positions[0])
        start = positions[0]
        prev  = positions[0]

        for pos in positions[1:]:
            if pos - prev <= gap:
                prev = pos
            else:
                if prev - start > best[1] - best[0]:
                    best = (start, prev)
                start = pos
                prev  = pos

        if prev - start > best[1] - best[0]:
            best = (start, prev)

        return best

    # ── Tier helper ───────────────────────────────────────────────────────────

    @staticmethod
    def _tier(score: float) -> str:
        if score >= 0.75:
            return "high"
        if score >= 0.50:
            return "medium"
        return "low"


# ══════════════════════════════════════════════════════════════════════════════
#  STATISTICAL ENRICHMENT ANALYSIS
# ══════════════════════════════════════════════════════════════════════════════

def compute_enrichment_statistics(
    residues: list[dict],
    threshold: float = 0.5,
) -> dict:
    """
    Test whether UniProt variants and PTM sites are statistically enriched
    in IDRs compared to ordered regions using Fisher's exact test.

    This provides an objective, statistically grounded validation that IDRs
    are not just randomly associated with variants/PTMs — addressing the
    limitation of the rule-based DFLS scoring system.

    Statistical test: Two-sided Fisher's exact test (scipy.stats.fisher_exact)
    Contingency table for variants:
        ┌────────────────┬────────────────┐
        │                │   IDR (≥0.5)   │   Ordered (<0.5) │
        ├────────────────┼────────────────┼──────────────────┤
        │  Has variant   │       a        │        b         │
        │  No variant    │       c        │        d         │
        └────────────────┴────────────────┴──────────────────┘

    The odds ratio (OR) indicates enrichment:
        OR > 1  →  variants enriched in IDRs (as expected biologically)
        OR < 1  →  variants depleted from IDRs
        p < 0.05 → statistically significant

    Disclaimer on DFLS scoring:
        The Disorder-Function Linkage Score (DFLS) uses heuristic weights
        (local=0.40, IDR mean=0.25, overlap=0.20, disease=0.15) derived
        from literature rationale, NOT optimised against a labelled benchmark.
        These weights are transparent and interpretable but not statistically
        calibrated. The Fisher's exact test below provides independent
        statistical evidence for IDR-function enrichment.

    Parameters
    ----------
    residues  : list[dict] – per-residue data from integrator.integrate()
    threshold : float      – disorder cutoff (default: 0.5)

    Returns
    -------
    dict with keys:
        variant_enrichment : dict
            odds_ratio, p_value, significant, table, interpretation
        ptm_enrichment : dict
            odds_ratio, p_value, significant, table, interpretation
        dfls_disclaimer : str
    """
    from scipy.stats import fisher_exact

    idr     = [r for r in residues if r["disorder"] >= threshold]
    ordered = [r for r in residues if r["disorder"] <  threshold]

    def _run_test(feature_key: str, label: str) -> dict:
        a = sum(1 for r in idr     if r.get(feature_key))   # IDR + has feature
        c = len(idr)     - a                                  # IDR + no feature
        b = sum(1 for r in ordered if r.get(feature_key))   # ordered + has feature
        d = len(ordered) - b                                  # ordered + no feature

        if a + b == 0:
            return {
                "odds_ratio":    None,
                "p_value":       None,
                "significant":   False,
                "table":         [[a, b], [c, d]],
                "interpretation": f"No {label} annotations found — test not applicable.",
            }

        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="two-sided")

        if p_value < 0.001:
            sig_label = "*** (p < 0.001)"
        elif p_value < 0.01:
            sig_label = "** (p < 0.01)"
        elif p_value < 0.05:
            sig_label = "* (p < 0.05)"
        else:
            sig_label = "ns (not significant)"

        if odds_ratio > 1 and p_value < 0.05:
            direction = f"UniProt {label} are significantly enriched in IDRs (OR > 1, p < 0.05)"
        elif odds_ratio < 1 and p_value < 0.05:
            direction = f"UniProt {label} are significantly depleted from IDRs (OR < 1, p < 0.05)"
        else:
            direction = "No statistically significant enrichment or depletion detected (p ≥ 0.05)"

        return {
            "odds_ratio":    round(float(odds_ratio), 3),
            "p_value":       round(float(p_value), 5),
            "significant":   p_value < 0.05,
            "significance":  sig_label,
            "table":         {
                "IDR_with":     a,
                "ordered_with": b,
                "IDR_without":  c,
                "ordered_without": d,
            },
            "interpretation": direction,
        }

    variant_result = _run_test("mutation", "variant/mutagenesis annotations")
    ptm_result     = _run_test("ptm",      "PTM sites")

    return {
        "variant_enrichment": variant_result,
        "ptm_enrichment":     ptm_result,
        "test_method":        "Fisher's exact test (two-sided), scipy.stats.fisher_exact",
        "idr_threshold":      threshold,
        "n_idr":              len(idr),
        "n_ordered":          len(ordered),
        "dfls_disclaimer": (
            "DFLS weights (local=0.40, IDR_mean=0.25, overlap=0.20, disease=0.15) "
            "are heuristic and literature-derived, NOT optimised against a benchmark. "
            "The Fisher's exact test above provides statistically grounded enrichment evidence "
            "independent of the DFLS score."
        ),
    }

