from logging import Logger
from pathlib import Path
from types import MappingProxyType
from typing import Final, TextIO, cast

from igvf_portal import utils
from igvf_portal.connection import PConnection, local_accession
from igvf_portal.constants import VERSION
from igvf_portal.enums import ContentType, IgvfMode, MultipleRecordsAction
from igvf_portal.types import AccessionId, IgvfRecord

HEADERS: Final[MappingProxyType[str, str]] = MappingProxyType({"accept": "application/json"})
STDIN: Final[Path] = Path("-")


def _get_content_type_record(
    analysis_set_record: IgvfRecord,
    content_type: ContentType,
    multiple_records_action: MultipleRecordsAction,
    connection: PConnection,
    logger: Logger,
) -> IgvfRecord | None:
    content_type_records = [
        file_record
        for file_record in analysis_set_record["files"]
        if content_type.is_wanted(file_record)
    ]
    for record in content_type_records:
        logger.info(f"Found {content_type.value} file with accession {record['accession']}.")
    num_found = len(content_type_records)
    match num_found, multiple_records_action:
        case 0 | 1, _:
            pass
        case _, MultipleRecordsAction.RAISE:
            pass
        case _, MultipleRecordsAction.KEEP_FILTERED:
            logger.info("Keeping filtered records.")
            # the embedded file records lack filtered, the file's own property
            content_type_records = [
                record
                for record in content_type_records
                if connection.lookup_record(record["accession"], frame="object").get(
                    "filtered", False
                )
            ]
        case _, MultipleRecordsAction.KEEP_UNFILTERED:
            logger.info("Keeping unfiltered records.")
            content_type_records = [
                record
                for record in content_type_records
                if not connection.lookup_record(record["accession"], frame="object").get(
                    "filtered", False
                )
            ]
    for record in content_type_records:
        logger.info(f"Kept {content_type.value} file with accession {record['accession']}.")
    match len(content_type_records), num_found:
        case 0, 0:
            return None
        case 0, _:
            # e.g. every candidate was filtered under KEEP_UNFILTERED. Returning None would quietly
            # drop this data type from the pipeline.
            raise ValueError(
                f"Found {num_found} {content_type.value} files for "
                f"{analysis_set_record['accession']}, but none satisfied {multiple_records_action}"
            )
        case 1, _:
            return content_type_records[0]
        case _:
            raise ValueError(
                f"Found {len(content_type_records)} {content_type.value} files for "
                f"{analysis_set_record['accession']}"
            )


def _write_download_entry(
    record: IgvfRecord | None,
    content_type: ContentType,
    accession: AccessionId,
    connection: PConnection,
    f_out: TextIO,
    logger: Logger,
    url_required: bool,
) -> None:
    """Use the specified record to write an aria2c download entry."""
    if record is None:
        if url_required:
            raise ValueError(f"Got no {content_type.value} files.")
        else:
            logger.info(f"Got no {content_type.value} files.")
    else:
        url = connection.get_record_http_url(record)
        logger.info(f"\tGot URL for {content_type.value}: {url}")
        f_out.write(f"{url}\n")
        f_out.write(f"  out={accession}.{content_type.extension}\n")


def _get_output_accession(
    input_record: IgvfRecord, content_type: ContentType, connection: PConnection
) -> AccessionId:
    """Get default output accession for saved download file names."""
    match content_type:
        case ContentType.PEAKS | ContentType.GENOME_REFERENCE:
            return input_record["accession"]
        case _:
            match input_record["file_set"]:
                case str(file_set_id):
                    return (
                        local_accession(file_set_id)
                        or connection.lookup_record(file_set_id, frame="object")["accession"]
                    )
                case _ as file_set_record:
                    return file_set_record["accession"]


def _file_content_type(file_record: IgvfRecord, requested: ContentType | None) -> ContentType:
    """Get the content type of a file named directly, checking that the pipeline can use it.

    Args:
        file_record: The file's record.
        requested: The content type the file was named for, if any. A file named for one content
            type (e.g. in a metadata file's fragments_file_accession column) must not be downloaded
            as another.
    """
    if file_record["content_type"] not in (
        ContentType.MATRIX.value,
        ContentType.FRAGMENTS.value,
        ContentType.PEAKS.value,
        ContentType.GENOME_REFERENCE.value,
    ):
        raise ValueError(
            f"Got accession for record with content_type: {file_record['content_type']}"
        )
    content_type = ContentType(file_record["content_type"])
    if requested is not None and content_type != requested:
        raise ValueError(
            f"{file_record['accession']} is a {content_type.value} file, but a "
            f"{requested.value} file was requested."
        )
    # Only the format is checked: a file named explicitly is wanted whatever its upload_status
    # (fix_bad_beds.nf downloads BEDs that failed validation).
    if file_record.get("file_format") not in content_type.file_formats:
        raise ValueError(
            f"{file_record['accession']} is a {content_type.value} file in format "
            f"{file_record.get('file_format')}, but only "
            f"{', '.join(sorted(content_type.file_formats))} can be used."
        )
    return content_type


def get_url(
    accession: str,
    *,
    igvf_portal_region: str = "us-west-2",
    output: Path = STDIN,
    igvf_mode: IgvfMode = IgvfMode.prod,
    multiple_records_action: MultipleRecordsAction = MultipleRecordsAction.KEEP_UNFILTERED,
    accession_delimiter: str = ";",
    content_type: ContentType | None = None,
    url_required: bool = False,
) -> None:
    """Get download URLs for RNA matrices, fragments, peaks, and reference FASTAs.

    Three forms are acceptible input accessions:
    1. Input accession can be for an AnalysisSet, in which case the IGVF Portal is queried to find
    matrix and fragment files.
    2. Alternatively it may be the accession for a matrix, fragments, peaks, or reference FASTA
    file. The output name uses its file_set accession, or its own accession for a reference FASTA.
    3. It can be an `accession_delimiter`-separated tuple specifying input_accession and
    output_accession. This works like cases 1 and 2 except that the output file-name is set to use
    the output accession as its base.

    Use the IGVF portal API to get the download URLs (which will be downloaded by aria2c).
    IGVF_API_KEY and IGVF_SECRET_KEY environment variables must be set to successfully
    log into the IGVF portal API.

    Args:
        accession: Analysis set accession to get URLs for.
        igvf_portal_region: S3 region for the IGVF portal S3 backing.
        output: File to write URLs to. If "-", write to stdout.
        igvf_mode: Which IGVF server to use: "prod" or "staging"
        multiple_records_action: If more than one matrix/fragments files are found:
            if KEEP_FILTERED, keep filtered records
            if KEEP_UNFILTERED, keep unfiltered records
            if RAISE, raise an exception if there are multiple records
            If only one record is found, keep it regardless of this setting.
        accession_delimiter: use this character to try to split accessions into input/output tuples
        content_type: If specified and the accession is for an AnalysisSet, only records with this
            content_type will be selected. If the accession is for a file, it must have this
            content_type.
        url_required: If True, then if a record cannot be found then raise an exception. If False
            then log a warning message.
    """
    utils.check_access_keys()
    logger = utils.get_logger_from_file(__file__)
    logger.info(f"Version: {VERSION}")

    connection = PConnection.new(igvf_mode, region_name=igvf_portal_region)
    if accession_delimiter in accession:
        input_accession, output_accession = cast(
            tuple[AccessionId, AccessionId], accession.split(accession_delimiter, 1)
        )
    else:
        input_accession = AccessionId(accession)
        output_accession = None
    input_record = connection.lookup_record(input_accession)

    if f"{output}" == "-":
        output = Path("/dev/stdout")

    with output.open("at") as f_out:
        if "AnalysisSet" in input_record["@type"]:
            if output_accession is None:
                output_accession = input_record["accession"]
            # lookup matrices and fragments from portal unless content_type is specified
            content_types = (
                (ContentType.MATRIX, ContentType.FRAGMENTS)
                if content_type is None
                else (content_type,)
            )
            for download_content_type in content_types:
                record = _get_content_type_record(
                    analysis_set_record=input_record,
                    content_type=download_content_type,
                    multiple_records_action=multiple_records_action,
                    connection=connection,
                    logger=logger,
                )
                _write_download_entry(
                    record=record,
                    content_type=download_content_type,
                    accession=output_accession,
                    connection=connection,
                    f_out=f_out,
                    logger=logger,
                    url_required=url_required,
                )
        elif "content_type" in input_record:
            file_content_type = _file_content_type(input_record, requested=content_type)
            if output_accession is None:
                output_accession = _get_output_accession(
                    input_record, content_type=file_content_type, connection=connection
                )
            _write_download_entry(
                record=input_record,
                content_type=file_content_type,
                accession=output_accession,
                connection=connection,
                f_out=f_out,
                logger=logger,
                url_required=url_required,
            )
        else:
            raise ValueError(
                f"Got accession for record with @type: {input_record.get('@type')} that does not "
                "have a content_type."
            )
