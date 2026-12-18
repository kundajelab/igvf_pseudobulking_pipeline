import csv
import json
import logging
import pickle
from collections import defaultdict
from collections.abc import Iterable, Iterator, Mapping
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from threading import Lock, local
from types import MappingProxyType
from typing import Final, cast
from zoneinfo import ZoneInfo, ZoneInfoNotFoundError

import gspread

from igvf_portal import utils
from igvf_portal.annotations_file_qc import AnnotationsFileQc
from igvf_portal.connection import PConnection
from igvf_portal.constants import VERSION
from igvf_portal.enums import IgvfMode, PseudobulkUploadStatus
from igvf_portal.types import AccessionId, IgvfRecord, PortalId, PseudobulkTrackerRow

_THREAD_LOCAL_DATA: local = local()

_DEFAULT_NUM_WORKERS: Final[int] = 16

_STATUS_ROW_COLORS: Mapping[str, Mapping[str, float]] = MappingProxyType(
    {
        "red": MappingProxyType({"red": 0.99, "green": 0.6, "blue": 0.53}),
        "yellow": MappingProxyType({"red": 1.0, "green": 1.0, "blue": 0.63}),
        "green": MappingProxyType({"red": 0.18, "green": 0.85, "blue": 0.33}),
        "orange": MappingProxyType({"red": 0.99, "green": 0.85, "blue": 0.53}),
        "magenta": MappingProxyType({"red": 1.0, "green": 0.24, "blue": 0.82}),
    }
)

_PREFERRED_ASSAY_TITLES: frozenset[str] = frozenset(
    {
        "10x multiome with MULTI-seq",
        "10x multiome",
        "Parse SPLiT-seq",
        "snATAC-seq",
        "SHARE-seq",
        "10x snATAC-seq with Scale pre-indexing",
    }
)

_NO_PSEUDOBULKS: Final[str] = "NO_PSEUDOBULKS"

# The Portal's "upload status not validated" audit can lag behind an upload while it validates the
# files, so for this long after the latest upload it is shown as in progress rather than an error.
_VALIDATION_GRACE_HOURS: Final[int] = 48


_ANNOTATIONS_DB: dict[AccessionId, tuple[str, AnnotationsFileQc, frozenset[AccessionId]]] = {}

type Blacklist = Mapping[AccessionId, frozenset[str]]
"""Map from cell annotations file accession to the md5sums of its versions not to pseudobulk."""


def _load_blacklist(blacklist_path: Path) -> Blacklist:
    """Load the blacklist of cell annotations files, or an empty one if the file does not exist.

    The file is a JSON object mapping each cell annotations file accession to a list of md5sums.

    Args:
        blacklist_path: Path to the blacklist JSON.

    Returns:
        Read-only map from cell annotations file accession to the blacklisted md5sums.
    """
    if not blacklist_path.exists():
        return MappingProxyType({})
    with blacklist_path.open("rt") as f_in:
        loaded: object = json.load(f_in)
    if not isinstance(loaded, dict):
        raise ValueError(f"{blacklist_path} must hold a JSON object, not {type(loaded).__name__}")
    blacklist: dict[AccessionId, frozenset[str]] = {}
    for accession, md5sums in loaded.items():
        if not isinstance(md5sums, list) or not all(isinstance(md5sum, str) for md5sum in md5sums):
            raise ValueError(
                f"{blacklist_path}: the value for {accession} must be a list of md5sum strings"
            )
        blacklist[AccessionId(accession)] = frozenset(md5sums)
    return MappingProxyType(blacklist)


def _clear_conditional_format_rules(
    spreadsheet: gspread.Spreadsheet, worksheet: gspread.Worksheet
) -> None:
    """Remove pre-existing conditional format rules on the worksheet.

    This keeps them from accumulating on re-upload.
    """
    metadata = spreadsheet.fetch_sheet_metadata()
    sheet_properties = next(
        sheet for sheet in metadata["sheets"] if sheet["properties"]["sheetId"] == worksheet.id
    )
    num_rules = len(sheet_properties.get("conditionalFormats", []))
    if num_rules == 0:
        return
    # Delete from the highest index down, since deleting shifts later indices.
    requests = [
        {"deleteConditionalFormatRule": {"sheetId": worksheet.id, "index": index}}
        for index in reversed(range(num_rules))
    ]
    spreadsheet.batch_update({"requests": requests})


def _utc_offset_hours(timezone_name: str) -> float:
    """Current offset of the named time zone from UTC, in hours (e.g. -7 for US Pacific, summer)."""
    try:
        offset = datetime.now(ZoneInfo(timezone_name)).utcoffset()
    except ZoneInfoNotFoundError, ValueError:
        offset = None
    if offset is None:
        logging.getLogger(__name__).warning(
            f"Unknown spreadsheet time zone '{timezone_name}': treating it as UTC, so the"
            f" {_VALIDATION_GRACE_HOURS}-hour validation window may be off by hours."
        )
        return 0.0
    return offset.total_seconds() / 3600


def _add_status_conditional_formatting(
    spreadsheet: gspread.Spreadsheet,
    worksheet: gspread.Worksheet,
    num_rows: int,
    num_cols: int,
    status_col_index: int,
    date_col_index: int,
    utc_offset_hours: float,
) -> None:
    """Color data rows by both statuses, with failure conditions taking priority.

    utc_offset_hours is the spreadsheet time zone's offset from UTC, since NOW() in a formula is in
    the spreadsheet's time zone but processed dates are in UTC. It is fixed at upload, so after a
    daylight saving change the validation window is off by an hour until the next upload.
    """
    status_col_letter = gspread.utils.rowcol_to_a1(1, status_col_index + 1).rstrip("1")
    date_col_letter = gspread.utils.rowcol_to_a1(1, date_col_index + 1).rstrip("1")
    # Complete statuses have the form "complete: <num_pseudobulks>".
    is_complete = (
        f"REGEXMATCH(${status_col_letter}2,"
        rf'"^{PseudobulkUploadStatus.COMPLETE.value}: \d+$")'
    )
    # Processed dates are uploaded as ISO 8601 text in UTC ("2026-10-01T14:55:25.533200+00:00"),
    # which Sheets does not read as a date, so build one from the date and time parts. IF rather
    # than AND, because an empty date would make DATEVALUE an error.
    processed_at = (
        f"(DATEVALUE(LEFT(${date_col_letter}2,10))+TIMEVALUE(MID(${date_col_letter}2,12,8)))"
    )
    utc_now = f"(NOW()-({utc_offset_hours})/24)"
    recently_processed = (
        f'IF(${date_col_letter}2="",FALSE,{utc_now}-{processed_at}<{_VALIDATION_GRACE_HOURS}/24)'
    )
    # Sheets uses the first matching rule, so the rules for choosing row color are:
    # if status starts with complete: green (good!)
    # elif status == CANNOT_PROCESS: red (input data has problems)
    # elif status == BLACKLISTED: red (this version of the annotations is not to be pseudobulked)
    # elif status == "upload status not validated": orange (portal is validating the upload)
    # elif status includes "upload status not validated" and the latest upload is under
    #   _VALIDATION_GRACE_HOURS old: orange (the audit may just be lagging validation)
    # elif status == "unattempted": yellow
    # else: magenta (the pseudobulks have status errors)
    rules = (
        (f"={is_complete}", _STATUS_ROW_COLORS["green"]),
        (
            f'=${status_col_letter}2="{PseudobulkUploadStatus.CANNOT_PROCESS.value}"',
            _STATUS_ROW_COLORS["red"],
        ),
        (
            f'=${status_col_letter}2="{PseudobulkUploadStatus.BLACKLISTED.value}"',
            _STATUS_ROW_COLORS["red"],
        ),
        (
            f'=${status_col_letter}2="upload status not validated"',
            _STATUS_ROW_COLORS["orange"],
        ),
        (
            f"=AND(REGEXMATCH(${status_col_letter}2,"
            f'"upload status not validated"),{recently_processed})',
            _STATUS_ROW_COLORS["orange"],
        ),
        (
            f'=${status_col_letter}2="unattempted"',
            _STATUS_ROW_COLORS["yellow"],
        ),
        ("=TRUE", _STATUS_ROW_COLORS["magenta"]),
    )
    grid_range = {
        "sheetId": worksheet.id,
        "startRowIndex": 1,  # Skip the header row.
        "endRowIndex": num_rows,
        "startColumnIndex": 0,
        "endColumnIndex": num_cols,
    }
    requests = [
        {
            "addConditionalFormatRule": {
                "rule": {
                    "ranges": [grid_range],
                    "booleanRule": {
                        "condition": {
                            "type": "CUSTOM_FORMULA",
                            "values": [{"userEnteredValue": formula}],
                        },
                        "format": {"backgroundColor": {**color}},
                    },
                },
                "index": index,
            }
        }
        for index, (formula, color) in enumerate(rules)
    ]
    spreadsheet.batch_update({"requests": requests})


def upload_dataframe_to_google_sheet(
    rows_tsv: Path,
    spreadsheet_url: str,
    worksheet_name: str,
    credentials_path: Path,
) -> None:
    """Upload the rows in the local TSV to the specified spreadsheet URL."""
    # Authenticate using the service-account JSON file.
    client = gspread.service_account(filename=credentials_path)

    # Open the existing Google Sheet.
    spreadsheet = client.open_by_url(spreadsheet_url)

    rows = utils.read_tsv(rows_tsv)
    fields = list(PseudobulkTrackerRow.__annotations__.keys())
    num_cols = len(fields)
    num_rows = len(rows)
    # Use the requested worksheet, creating it if necessary.
    try:
        worksheet = spreadsheet.worksheet(worksheet_name)
    except gspread.WorksheetNotFound:
        worksheet = spreadsheet.add_worksheet(
            title=worksheet_name,
            rows=max(num_rows, 100),
            cols=max(num_cols, 10),
        )

    # Replace the previous contents.
    worksheet.clear()
    worksheet.update(rows, f"A1:{gspread.utils.rowcol_to_a1(num_rows, num_cols)}")

    _clear_conditional_format_rules(spreadsheet, worksheet)
    _add_status_conditional_formatting(
        spreadsheet,
        worksheet,
        num_rows=num_rows,
        num_cols=num_cols,
        status_col_index=fields.index("pseudobulking status"),
        date_col_index=fields.index("processed date"),
        utc_offset_hours=_utc_offset_hours(spreadsheet.timezone),
    )


def _write_tsv(outfile: Path, rows: Iterable[PseudobulkTrackerRow]) -> None:
    """Write rows as a TSV at the specified path."""
    outfile.parent.mkdir(exist_ok=True)
    with outfile.open("wt") as f_out:
        writer = csv.DictWriter(
            f_out,
            fieldnames=PseudobulkTrackerRow.__annotations__.keys(),
            delimiter="\t",
            quoting=csv.QUOTE_NONE,
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
            f_out.flush()


# The only fields the tracker reads from a pseudobulk set. audit.ERROR.category narrows its audit to
# the error categories, in the same {"audit": {"ERROR": [{"category": ...}]}} shape a full record
# has.
_PSEUDOBULK_SEARCH_FIELDS: Final[tuple[str, ...]] = (
    "@id",
    "creation_timestamp",
    "audit.ERROR.category",
)


def _get_all_pseudobulk_audit_errors_and_timestamps(
    connection: PConnection,
    analysis_accessions: Iterable[AccessionId],
) -> tuple[set[str], list[str]]:
    """Find the audit errors and creation dates of every PseudobulkSet from these analysis sets.

    One search covers them all (split into a few if the list is long enough to need it), returning
    only the fields used here, and each PseudobulkSet once. It replaces looking up each analysis
    set's input_for and then fetching every record in it in full. Search reads the same index as
    those lookups, so the results are just as current.
    """
    audit_failures: set[str] = set()
    submission_timestamps: list[str] = []

    for pseudobulk_record in connection.search_records_matching_any(
        "PseudobulkSet",
        "input_file_sets.accession",
        analysis_accessions,
        field=_PSEUDOBULK_SEARCH_FIELDS,
    ):
        _update_pseudobulk_audit_errors_and_date(
            pseudobulk_record=pseudobulk_record,
            connection=connection,
            audit_failures=audit_failures,
            submission_timestamps=submission_timestamps,
        )

    return audit_failures, submission_timestamps


def _update_pseudobulk_audit_errors_and_date(
    pseudobulk_record: Mapping[str, object],
    connection: PConnection,
    audit_failures: set[str],
    submission_timestamps: list[str],
) -> None:
    """Add one PseudobulkSet's audit error categories and creation date to the running totals."""
    timestamp = pseudobulk_record.get("creation_timestamp", None)
    if timestamp is None:
        connection.logger.warning(f"{pseudobulk_record.get('@id')} has no creation_timestamp")
        timestamp = "1900-01-01T00:00:00.000000+00:00"
    submission_timestamps.append(cast(str, timestamp))
    audit_failures.update(
        f"{cast(dict[str, str], error).get('category')}"
        for error in cast(
            dict[str, dict[str, list[object]]], pseudobulk_record.get("audit", {})
        ).get("ERROR", [])
    )


def _process_analysis_set(
    connection: PConnection, analysis_set: IgvfRecord
) -> tuple[AnnotationsFileQc | None, frozenset[AccessionId]]:
    """Get annotations file QC and the analysis set accessions it lists for an AnalysisSet."""
    annotations_file: IgvfRecord | None = None
    annotations_file_date_stamp: float | None = None
    # analysis sets come from search_records' object frame, where files are @ids, not records
    for file_id in cast(list[PortalId], analysis_set.get("files", [])):
        record = connection.lookup_record(file_id, frame="object")
        if (
            record.get("content_type") == "cell annotations"
            and record.get("status") != "deleted"
            and record.get("upload_status") != "invalidated"
        ):
            record_date = record.get("creation_timestamp", None)
            record_stamp = (
                float("-inf")
                if record_date is None
                else datetime.fromisoformat(record_date).timestamp()
            )
            if annotations_file_date_stamp is None or annotations_file_date_stamp < record_stamp:
                if annotations_file_date_stamp is not None:
                    connection.logger.warning(
                        f"Multiple cell annotations files for {analysis_set['@id']}"
                    )
                annotations_file = record
                annotations_file_date_stamp = record_stamp

    if annotations_file is None or "accession" not in annotations_file:
        return None, frozenset()
    annotations_accession = annotations_file["accession"]
    # the object frame of the file record just fetched already carries its md5sum
    md5sum = annotations_file["md5sum"]
    match _ANNOTATIONS_DB.get(annotations_accession):
        case db_md5sum, annotations_file_qc, analysis_accessions if db_md5sum == md5sum:
            # Entries pickled before AnnotationsFileQc recorded the md5sum load without it, and
            # reading it would raise. It is the one just matched, so fill it in.
            if not hasattr(annotations_file_qc, "md5sum"):
                annotations_file_qc.md5sum = md5sum
            return annotations_file_qc, analysis_accessions
        case _:
            with connection.read_remote_bytes(key=annotations_accession, decompress=True) as f_in:
                metadata_rows = utils.read_tsv_bytes(f_in)
            try:
                annotations_file_qc = AnnotationsFileQc.qc(
                    connection=connection,
                    annotations_file_accession=annotations_accession,
                    md5sum=md5sum,
                    metadata_rows=metadata_rows,
                )
            except Exception as exception:
                raise ValueError(f"Error QC-ing {annotations_accession}") from exception
            analysis_accessions = frozenset(
                {analysis_set["accession"]}
                | AnnotationsFileQc.get_column_accessions(metadata_rows, "analysis_set_accession")
            )

            _ANNOTATIONS_DB[annotations_accession] = (
                md5sum,
                annotations_file_qc,
                analysis_accessions,
            )
            return annotations_file_qc, analysis_accessions


def _get_tracker_row(
    analysis_set: IgvfRecord,
) -> tuple[str, PseudobulkTrackerRow | str, frozenset[str] | None]:
    """For the given AnalysisSet, find required pseudobulk info.

    Args:
        analysis_set: an AnalysisSet record (object frame) that might be pseudobulked.

    Returns:
        analysis_set accession
        PseudobulkTrackerRow with quality info
        required CL_ids for this set.
    """
    analysis_set_id = analysis_set["@id"]
    try:
        assay = set(analysis_set.get("preferred_assay_titles", ["NONE"]))
        if len(assay & _PREFERRED_ASSAY_TITLES) == 0:
            return (
                analysis_set["accession"],
                f"bad preferred assay titles: {','.join(sorted(assay))}",
                None,
            )

        connection = _THREAD_LOCAL_DATA.connection
        annotations_file_qc, analysis_accessions = _process_analysis_set(connection, analysis_set)

        # Save annotation file info
        if annotations_file_qc is None:
            return str(analysis_set["accession"]), "no cell annotations", None

        audit_errors, submission_timestamps = _get_all_pseudobulk_audit_errors_and_timestamps(
            connection=connection,
            analysis_accessions=analysis_accessions,
        )

        upload_date = (
            None
            if len(submission_timestamps) == 0
            else max(
                submission_timestamps,
                key=lambda s: datetime.fromisoformat(s).timestamp(),
            )
        )
        num_pseudobulks = len(submission_timestamps)

        blacklist: Blacklist = _THREAD_LOCAL_DATA.blacklist
        is_blacklisted = annotations_file_qc.md5sum in blacklist.get(
            annotations_file_qc.annotations_file_accession, frozenset()
        )
        pseudobulking_status: str = (
            ",".join(sorted(audit_errors))
            if len(audit_errors) > 0
            else (
                PseudobulkUploadStatus.BLACKLISTED.value
                if is_blacklisted
                else PseudobulkUploadStatus.UNATTEMPTED.value
                if annotations_file_qc.can_process
                else PseudobulkUploadStatus.CANNOT_PROCESS.value
            )
            if upload_date is None
            else _NO_PSEUDOBULKS
            if num_pseudobulks == 0
            else f"{PseudobulkUploadStatus.COMPLETE.value}: {num_pseudobulks}"
        )
        row: PseudobulkTrackerRow = {
            "principal analysis set accession": f"{analysis_set['accession']}",
            "annotation file accession": f"{annotations_file_qc.annotations_file_accession}",
            "lab": f"{annotations_file_qc.lab}",
            "pseudobulking status": pseudobulking_status,
            "processed date": "" if upload_date is None else upload_date,
            "missing annotations columns": ",".join(annotations_file_qc.missing_columns),
            "uniform pipeline status": annotations_file_qc.uniform_pipeline_status,
        }
        return str(analysis_set["accession"]), row, annotations_file_qc.cl_ids
    except Exception as exception:
        raise RuntimeError(f"Getting tracker row for {analysis_set_id}") from exception


def _iter_rows(
    analysis_sets: Iterable[IgvfRecord] | None,
    logger: logging.Logger,
    igvf_mode: IgvfMode,
    cl_ids_to_update: defaultdict[str, list[str]],
    num_workers: int,
    blacklist: Blacklist,
) -> Iterator[PseudobulkTrackerRow]:
    """Iterate over principal analysis sets and yield PseudobulkTrackerRows with their status."""
    if analysis_sets is None:
        raise ValueError("No principal analysis sets were found")
    logger.info(f"Scanning analysis sets with {num_workers} workers.")
    lock = Lock()
    with ThreadPoolExecutor(
        max_workers=num_workers, initializer=_init_worker, initargs=(igvf_mode, lock, blacklist)
    ) as executor:
        for result in executor.map(_get_tracker_row, analysis_sets, buffersize=2 * num_workers):
            match result:
                case accession, str(reason), _:
                    logger.warning(f"Skipping analysis set {accession} with {reason}.")
                case accession, row, cl_ids:
                    date_info = (
                        ""
                        if len(row["processed date"]) == 0
                        else f" (uploaded {row['processed date']})"
                    )
                    num_cl_ids = 0 if cl_ids is None else len(cl_ids)
                    logger.info(
                        f"Found analysis set {accession} with status "
                        f"'{row['pseudobulking status']}'{date_info} and {num_cl_ids} unique "
                        "CL_ids."
                    )
                    if cl_ids is not None:
                        for cl_id in cl_ids:
                            cl_ids_to_update[cl_id].append(accession)
                    yield row


def _init_worker(
    igvf_mode: IgvfMode,
    lock: Lock,
    blacklist: Blacklist,
) -> None:
    """Initialize workers in other threads."""
    _THREAD_LOCAL_DATA.connection = PConnection.new(igvf_mode=igvf_mode, lock=lock)
    # NOTE: shared rather than copied, which is safe because it is read-only
    _THREAD_LOCAL_DATA.blacklist = blacklist


def _load_annotations_db(
    output: Path, invalidate_db: Iterable[str], logger: logging.Logger
) -> Path:
    """Load annotations database and return path to it."""
    output.mkdir(exist_ok=True, parents=True)
    database_path = output / "tracker_db.pickle"
    if database_path.exists():
        with database_path.open("rb") as f_in:
            global _ANNOTATIONS_DB
            _ANNOTATIONS_DB = pickle.load(f_in)
        for invalidate_ids in invalidate_db:
            for invalidate_id in invalidate_ids.split(","):
                try:
                    _ANNOTATIONS_DB.pop(invalidate_id.strip())
                except KeyError:
                    logger.warning(
                        f"'{invalidate_id}' cannot be invalidated because it is not in the tracker"
                        "database."
                    )
    return database_path


def track_pseudobulks(
    *,
    output: Path = Path("."),
    compute: bool = True,
    upload: bool = True,
    spreadsheet_url: str = (
        "https://docs.google.com/spreadsheets/d/1iaz5iqB1X_rIE1jnc6y1gKrfQrNDPCrjT-IuVFVadK8/edit"
    ),
    google_service_account_json: Path | None = None,
    num_workers: int = _DEFAULT_NUM_WORKERS,
    igvf_mode: IgvfMode = IgvfMode.prod,
    invalidate_db: Iterable[str] = (),
) -> None:
    """Write pseudobulk data set status to a table.

    To upload to google sheets, yout must pass --upload, as well as specify spreadsheet_url and
    google_service_account_json.

    Args:
        output: Path to write output table (as a TSV). If it holds a blacklist.json, mapping cell
            annotations file accessions to lists of md5sums, unpseudobulked analysis sets whose
            annotations file has a listed md5sum are marked blacklisted.
        compute: If True, compute statuses and write to TSV. If False, use existing local TSV for
            upload.
        upload: If True, upload to google sheets.
        spreadsheet_url: URL to google sheet to update.
        google_service_account_json: Path to google service account JSON.
        num_workers: Number of connections to the IGVF Portal. Must be >= 1.
        igvf_mode: Which IGVF server to use: "prod" or "staging"
        invalidate_db: Comma-separated list of annotations file accessions to remove from the
            tracker database and recompute the accessions for. Advanced use only, rarely needed.
    """
    utils.check_access_keys()
    # the root logger is outrageously noisy on info: move it to warning
    logging.getLogger().setLevel(logging.WARNING)
    # get the logger for this tool, and set its level to info
    logger = utils.get_logger_from_file(__file__)
    utils.setup_logger(logger, level=logging.INFO)

    logger.info(f"Version: {VERSION}")
    if upload and (google_service_account_json is None or not google_service_account_json.exists()):
        raise ValueError(
            "google_service_account_json must point to a valid credentials JSON to upload."
        )

    database_path = _load_annotations_db(output=output, invalidate_db=invalidate_db, logger=logger)

    blacklist = _load_blacklist(output / "blacklist.json")

    pseudobulk_status_tsv = output / "pseudobulk_status.tsv"
    if compute:
        # Log in to IGVF Portal
        connection = PConnection.new(igvf_mode=igvf_mode)

        # Query all primary analysis sets with cell annotations
        analysis_set_records = connection.search_records(
            "AnalysisSet",
            field_filters={
                "status!": "deleted",
                "file_set_type": "principal analysis",
                "files.content_type": "cell annotations",
            },
        )
        if len(analysis_set_records) == 0:
            raise ValueError("No principal analysis sets were found")
        # search_records returns each AnalysisSet in its object frame
        analysis_sets = cast(list[IgvfRecord], analysis_set_records)

        # Iterate through all queried primary analysis sets.
        # As a side effect update a set with all the CL_ids
        cl_ids = defaultdict(list)
        try:
            rows_iter = _iter_rows(
                analysis_sets,
                logger=logger,
                igvf_mode=igvf_mode,
                cl_ids_to_update=cl_ids,
                num_workers=num_workers,
                blacklist=blacklist,
            )
            logger.info(f"Writing tracker rows to {pseudobulk_status_tsv}")
            _write_tsv(
                pseudobulk_status_tsv,
                sorted(
                    rows_iter,
                    key=lambda row: (
                        row["lab"],
                        row["pseudobulking status"],
                        row["annotation file accession"],
                    ),
                ),
            )
        finally:
            # save any changes to the database
            with database_path.open("wb") as f_out:
                pickle.dump(_ANNOTATIONS_DB, f_out)

        # now we've iterated through the rows and have all the unique CL_ids. Find the existing
        # CL_ids on the portal
        # only term_id is needed, so ask for just that
        portal_cl_ids = {
            cast(str, term_id)
            for record in connection.search_records(
                "SampleTerm", field_filters={"status!": "deleted"}, field="term_id"
            )
            if (term_id := record.get("term_id")) is not None
        }
        missing_ids = sorted(set(cl_ids.keys()) - portal_cl_ids)
        cli_ids_out = output / "missing_cl_ids.txt"
        logger.info(f"Writing {len(missing_ids)} missing CL_ids to {cli_ids_out}")
        cli_ids_out.parent.mkdir(exist_ok=True, parents=True)
        with cli_ids_out.open("wt") as f_out:
            f_out.write("missing_id\tanalysis_accessions\n")
            for missing_id in missing_ids:
                analysis_accessions = ",".join(cl_ids[missing_id])
                f_out.write(f"{missing_id}\t{analysis_accessions}\n")

    if upload:
        if google_service_account_json is None or not google_service_account_json.exists():
            raise ValueError(
                "google_service_account_json must point to a valid credentials JSON to upload."
            )
        logger.info(f"Uploading to {spreadsheet_url}")
        upload_dataframe_to_google_sheet(
            pseudobulk_status_tsv,
            spreadsheet_url=spreadsheet_url,
            worksheet_name="IGVF annotation files",
            credentials_path=google_service_account_json,
        )

    logger.info("Finished.")
