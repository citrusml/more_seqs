"""Collect and summarize OMA root HOG statistics for eukaryotic reference species."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import statistics
from typing import Dict, List, Optional, Sequence, Set, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

OMA_API_BASE = "https://omabrowser.org/api"


@dataclass(frozen=True)
class ProteinRecord:
    """Minimal protein metadata retrieved from OMA REST API.

    Attributes
    ----------
    omaid : str
        OMA protein identifier (e.g., ``HUMAN00001``).
    species_code : str
        Five-letter UniProt/OMA species mnemonic (e.g., ``HUMAN``).
    root_hog_id : str
        Root HOG identifier (e.g., ``HOG:F1075792``), or empty string if unassigned.
    sequence_length : int
        Protein sequence length in amino acids (``aa``).
    is_main_isoform : bool
        Whether this entry is the main isoform of its gene in OMA.
    """

    omaid: str
    species_code: str
    root_hog_id: str
    sequence_length: int
    is_main_isoform: bool
    oma_hog_id: str = ""


@dataclass(frozen=True)
class HogSummary:
    """Aggregated statistics for a single root HOG across reference species.

    Attributes
    ----------
    root_hog_id : str
        Root HOG identifier (e.g., ``HOG:F1075792``).
    has_human_main_isoform : bool
        True if the root HOG contains at least one ``HUMAN`` main isoform.
    species_count : int
        Number of unique reference species represented (``species``).
    member_count : int
        Total number of member sequences in the reference species (``sequences``).
    avg_length : float
        Mean sequence length across member sequences (``aa``).
    """

    root_hog_id: str
    has_human_main_isoform: bool
    species_count: int
    member_count: int
    avg_length: float


@dataclass(frozen=True)
class FilterStageStats:
    """Summary counts for a single HOG filtering stage.

    Attributes
    ----------
    stage_name : str
        Human-readable label for the filtering stage.
    hog_count : int
        Number of root HOGs passing this stage (``hogs``).
    total_members : int
        Total number of sequences across passing HOGs (``sequences``).
    total_unique_species_seqs : int
        Sum of unique species counts across passing HOGs, i.e., sequence count
        if reduced to one representative sequence per species (``sequences``).
    median_members : float
        Median member count per HOG (``sequences``).
    max_members : int
        Maximum member count among passing HOGs (``sequences``).
    median_species : float
        Median reference species count per HOG (``species``).
    """

    stage_name: str
    hog_count: int
    total_members: int
    total_unique_species_seqs: int
    median_members: float
    max_members: int
    median_species: float


def extract_root_hog_id(oma_hog_id: Optional[str]) -> str:
    """Extract the root HOG identifier from an OMA HOG ID string.

    Parameters
    ----------
    oma_hog_id : Optional[str]
        Full OMA HOG identifier (e.g., ``"HOG:F1075792.1bj.27aa"``), or ``None``.

    Returns
    -------
    str
        Root HOG identifier (e.g., ``"HOG:F1075792"``), or ``""`` if empty/None.
    """
    if not oma_hog_id:
        return ""
    return oma_hog_id.split(".", 1)[0].strip()


def load_species_codes(taxa_tsv_path: Path) -> List[str]:
    """Load 5-letter species codes from a taxa TSV file.

    Parameters
    ----------
    taxa_tsv_path : Path
        Path to TSV file where column 1 is the 5-letter species code.

    Returns
    -------
    List[str]
        Ordered list of unique 5-letter species codes.
    """
    codes: List[str] = []
    seen: Set[str] = set()
    with taxa_tsv_path.open("r", encoding="utf-8") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            code = stripped.split("\t")[0].strip()
            if code and code not in seen:
                seen.add(code)
                codes.append(code)
    return codes


def _build_session(timeout: int = 30) -> requests.Session:
    """Create a requests Session configured with retry/backoff."""
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=16, pool_maxsize=16)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update({"Accept": "application/json"})
    return session


def _fetch_species_page(
    session: requests.Session,
    species_code: str,
    page: int,
    per_page: int,
    timeout: int,
) -> Tuple[int, List[Dict[str, object]], int]:
    """Fetch a single paginated proteins response for a species from OMA API."""
    url = f"{OMA_API_BASE}/genome/{species_code}/proteins/"
    resp = session.get(
        url,
        params={"page": page, "per_page": per_page},
        timeout=timeout,
    )
    resp.raise_for_status()
    total_count = int(resp.headers.get("X-Total-Count", "0"))
    data = resp.json()
    return page, data, total_count


def _parse_api_entry(entry: Dict[str, object], species_code: str) -> ProteinRecord:
    """Convert a raw OMA API protein JSON object into a ProteinRecord."""
    raw_hog_id = entry.get("oma_hog_id")
    full_hog_id = str(raw_hog_id).strip() if raw_hog_id else ""
    return ProteinRecord(
        omaid=str(entry.get("omaid", "")),
        species_code=species_code,
        root_hog_id=extract_root_hog_id(full_hog_id),
        sequence_length=int(entry.get("sequence_length", 0)),  # type: ignore[arg-type]
        is_main_isoform=bool(entry.get("is_main_isoform", False)),
        oma_hog_id=full_hog_id,
    )


def fetch_species_proteins(
    species_code: str,
    cache_dir: Path,
    per_page: int = 1000,
    max_workers: int = 4,
    timeout: int = 30,
    use_cache: bool = True,
) -> List[ProteinRecord]:
    """Fetch all protein records for one species from OMA REST API or cache.

    Parameters
    ----------
    species_code : str
        Five-letter OMA species code (e.g., ``HUMAN``).
    cache_dir : Path
        Directory where compressed per-species cache files are stored.
    per_page : int, optional
        Number of protein entries per API page (``entries``), by default 1000.
    max_workers : int, optional
        Number of concurrent page requests (``threads``), by default 4.
    timeout : int, optional
        HTTP request timeout in seconds (``s``), by default 30.
    use_cache : bool, optional
        If True, read/write gzipped JSON cache under ``cache_dir``.

    Returns
    -------
    List[ProteinRecord]
        List of protein records for ``species_code``.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / f"{species_code}.json.gz"

    if use_cache and cache_path.exists():
        with gzip.open(cache_path, "rt", encoding="utf-8") as gz_in:
            raw_records = json.load(gz_in)
        return [ProteinRecord(**rec) for rec in raw_records]

    session = _build_session(timeout=timeout)
    _, first_data, total_count = _fetch_species_page(
        session, species_code, page=1, per_page=per_page, timeout=timeout
    )
    records: List[ProteinRecord] = [
        _parse_api_entry(item, species_code) for item in first_data
    ]

    total_pages = (total_count + per_page - 1) // per_page if total_count > 0 else 1
    if total_pages > 1:
        pages_data: Dict[int, List[ProteinRecord]] = {}
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            futures = {
                executor.submit(
                    _fetch_species_page,
                    session,
                    species_code,
                    page,
                    per_page,
                    timeout,
                ): page
                for page in range(2, total_pages + 1)
            }
            for future in as_completed(futures):
                page_num, page_json, _ = future.result()
                pages_data[page_num] = [
                    _parse_api_entry(item, species_code) for item in page_json
                ]
        for page_num in range(2, total_pages + 1):
            records.extend(pages_data[page_num])

    if use_cache:
        serializable = [
            {
                "omaid": r.omaid,
                "species_code": r.species_code,
                "root_hog_id": r.root_hog_id,
                "sequence_length": r.sequence_length,
                "is_main_isoform": r.is_main_isoform,
                "oma_hog_id": r.oma_hog_id,
            }
            for r in records
        ]
        with gzip.open(cache_path, "wt", encoding="utf-8") as gz_out:
            json.dump(serializable, gz_out)

    return records


def aggregate_hogs(records: Sequence[ProteinRecord]) -> List[HogSummary]:
    """Aggregate protein records into per-root-HOG summary statistics.

    Parameters
    ----------
    records : Sequence[ProteinRecord]
        Protein records across the reference species set.

    Returns
    -------
    List[HogSummary]
        Sorted list of ``HogSummary`` objects (one per non-empty ``root_hog_id``).
    """
    grouped: Dict[str, List[ProteinRecord]] = {}
    for rec in records:
        if not rec.root_hog_id:
            continue
        grouped.setdefault(rec.root_hog_id, []).append(rec)

    summaries: List[HogSummary] = []
    for root_hog_id, members in sorted(grouped.items()):
        species_set = {m.species_code for m in members}
        has_human_main = any(
            m.species_code == "HUMAN" and m.is_main_isoform for m in members
        )
        avg_len = sum(m.sequence_length for m in members) / len(members)
        summaries.append(
            HogSummary(
                root_hog_id=root_hog_id,
                has_human_main_isoform=has_human_main,
                species_count=len(species_set),
                member_count=len(members),
                avg_length=avg_len,
            )
        )
    return summaries


def summarize_stage(stage_name: str, hogs: Sequence[HogSummary]) -> FilterStageStats:
    """Compute summary statistics for a filtered list of root HOGs.

    Parameters
    ----------
    stage_name : str
        Label describing the filter stage.
    hogs : Sequence[HogSummary]
        Filtered root HOG summaries.

    Returns
    -------
    FilterStageStats
        Aggregated counts and medians for the stage.
    """
    if not hogs:
        return FilterStageStats(
            stage_name=stage_name,
            hog_count=0,
            total_members=0,
            total_unique_species_seqs=0,
            median_members=0.0,
            max_members=0,
            median_species=0.0,
        )

    member_counts = [h.member_count for h in hogs]
    species_counts = [h.species_count for h in hogs]
    return FilterStageStats(
        stage_name=stage_name,
        hog_count=len(hogs),
        total_members=sum(member_counts),
        total_unique_species_seqs=sum(species_counts),
        median_members=float(statistics.median(member_counts)),
        max_members=max(member_counts),
        median_species=float(statistics.median(species_counts)),
    )


def evaluate_filter_stages(summaries: Sequence[HogSummary]) -> List[FilterStageStats]:
    """Evaluate all filtering stages from the PDF and user criteria.

    Parameters
    ----------
    summaries : Sequence[HogSummary]
        All aggregated root HOG summaries across the 50 reference species.

    Returns
    -------
    List[FilterStageStats]
        Ordered list of stage statistics comparing no-member-limit vs. `<100`
        member limit and average length `<= 1000` aa filters.
    """
    human_main = [h for h in summaries if h.has_human_main_isoform]
    ge20_species = [h for h in human_main if h.species_count >= 20]
    ge20_len1000 = [h for h in ge20_species if h.avg_length <= 1000.0]

    pdf_lt100 = [h for h in ge20_species if h.member_count < 100]
    pdf_lt100_len1000 = [h for h in pdf_lt100 if h.avg_length <= 1000.0]

    return [
        summarize_stage("0_all_root_hogs_in_50_species", summaries),
        summarize_stage("1_contains_HUMAN_main_isoform", human_main),
        summarize_stage("2_HUMAN_main_and_species>=20_(no_member_limit)", ge20_species),
        summarize_stage("3_HUMAN_main_and_species>=20_and_avglen<=1000", ge20_len1000),
        summarize_stage("4_PDF_SecondTry_members<100", pdf_lt100),
        summarize_stage("5_PDF_SecondTry_members<100_and_avglen<=1000", pdf_lt100_len1000),
    ]


def evaluate_bacterial_filter_stages(
    summaries: Sequence[HogSummary],
) -> List[FilterStageStats]:
    """Evaluate filtering stages for bacterial reference species (no HUMAN constraint).

    Parameters
    ----------
    summaries : Sequence[HogSummary]
        All aggregated root HOG summaries across the 50 bacterial reference species.

    Returns
    -------
    List[FilterStageStats]
        Ordered list of stage statistics for `species >= 20` (no member limit),
        `avg_length <= 1000` aa, `< 100` members, and `species >= 10` reference.
    """
    ge20_species = [h for h in summaries if h.species_count >= 20]
    ge20_len1000 = [h for h in ge20_species if h.avg_length <= 1000.0]

    lt100 = [h for h in ge20_species if h.member_count < 100]
    lt100_len1000 = [h for h in lt100 if h.avg_length <= 1000.0]

    ge10_species = [h for h in summaries if h.species_count >= 10]

    return [
        summarize_stage("0_all_root_hogs_in_50_species", summaries),
        summarize_stage("1_species>=20_(no_member_limit)", ge20_species),
        summarize_stage("2_species>=20_and_avglen<=1000", ge20_len1000),
        summarize_stage("3_species>=20_members<100", lt100),
        summarize_stage("4_species>=20_members<100_and_avglen<=1000", lt100_len1000),
        summarize_stage("5_ref_species>=10_(no_member_limit)", ge10_species),
    ]


@dataclass(frozen=True)
class SubHogResult:
    """Result of recursively splitting a root HOG by OMA sub-HOG hierarchy.

    Attributes
    ----------
    subhog_id : str
        Terminal sub-HOG identifier (e.g., ``HOG:F1038699.1a``).
    root_hog_id : str
        Parent root HOG identifier.
    species_count : int
        Number of unique reference species in this sub-HOG (``species``).
    member_count : int
        Total number of member sequences in this sub-HOG (``sequences``).
    is_single_copy : bool
        True if ``member_count == species_count`` (no paralogs remain).
    """

    subhog_id: str
    root_hog_id: str
    species_count: int
    member_count: int
    is_single_copy: bool


def split_root_hog_by_subhogs(
    root_hog_id: str,
    members: Sequence[ProteinRecord],
    min_species: int = 20,
    inherit_ancestral: bool = True,
) -> List[SubHogResult]:
    """Recursively split a root HOG into terminal sub-HOGs spanning >= ``min_species``.

    At any sub-HOG node ``prefix``, if its members already have no paralogs
    (``member_count == species_count``), it is returned as a single-copy sub-HOG.
    Otherwise, immediate child sub-HOGs spanning at least ``min_species`` are
    recursed into; if ``inherit_ancestral`` is True, pre-duplication sequences
    assigned to ``prefix`` itself (not any ``prefix.*`` child) are inherited by
    each child sub-HOG as outgroups. If no child spans ``min_species``,
    ``prefix`` is returned as a terminal sub-HOG.

    Parameters
    ----------
    root_hog_id : str
        Root HOG identifier.
    members : Sequence[ProteinRecord]
        Protein records belonging to ``root_hog_id`` (with ``oma_hog_id`` populated).
    min_species : int, optional
        Minimum number of unique reference species required (``species``), by default 20.
    inherit_ancestral : bool, optional
        If True, pre-duplication sequences at ``prefix`` are inherited by each
        child sub-HOG, by default True.

    Returns
    -------
    List[SubHogResult]
        List of terminal sub-HOGs extracted from ``root_hog_id``.
    """
    results: List[SubHogResult] = []

    def _recurse(prefix: str, subset: Sequence[ProteinRecord]) -> None:
        species_cnt = len({m.species_code for m in subset})
        if species_cnt < min_species:
            return
        member_cnt = len(subset)
        if member_cnt == species_cnt:
            results.append(
                SubHogResult(
                    subhog_id=prefix,
                    root_hog_id=root_hog_id,
                    species_count=species_cnt,
                    member_count=member_cnt,
                    is_single_copy=True,
                )
            )
            return

        # Group by immediate next token after `prefix.`, separating pre-duplication
        # sequences assigned directly to `prefix` (or an ancestor of `prefix`).
        depth_prefix = prefix + "."
        children: Dict[str, List[ProteinRecord]] = {}
        ancestral: List[ProteinRecord] = []
        for m in subset:
            if m.oma_hog_id.startswith(depth_prefix):
                rest = m.oma_hog_id[len(depth_prefix) :]
                next_tok = rest.split(".", 1)[0]
                child_id = f"{prefix}.{next_tok}"
                children.setdefault(child_id, []).append(m)
            else:
                ancestral.append(m)

        if not children:
            results.append(
                SubHogResult(
                    subhog_id=prefix,
                    root_hog_id=root_hog_id,
                    species_count=species_cnt,
                    member_count=member_cnt,
                    is_single_copy=False,
                )
            )
            return

        valid_children = []
        for cid, c_members in sorted(children.items()):
            combined = c_members + ancestral if inherit_ancestral else c_members
            if len({m.species_code for m in combined}) >= min_species:
                valid_children.append((cid, combined))

        should_descend = len(valid_children) >= 2 or (
            len(valid_children) == 1 and len(valid_children[0][1]) < len(subset)
        )
        if should_descend:
            for cid, combined in valid_children:
                _recurse(cid, combined)
        else:
            results.append(
                SubHogResult(
                    subhog_id=prefix,
                    root_hog_id=root_hog_id,
                    species_count=species_cnt,
                    member_count=member_cnt,
                    is_single_copy=False,
                )
            )

    _recurse(root_hog_id, members)
    return results
