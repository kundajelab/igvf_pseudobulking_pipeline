import dataclasses
from typing import Literal, NewType, NotRequired, TypedDict

PseudobulkId = NewType("PseudobulkId", str)

PortalId = NewType("PortalId", str)
"""New str type exclusively for @id field on the IGVF Portal."""

Alias = NewType("Alias", str)
"""New str type exclusively for aliases."""

CellType = NewType("CellType", str)
"""New str type exclusively for cell types."""

SampleId = NewType("SampleId", str)
"""New str type exclusively for sample IDs."""

AccessionId = NewType("AccessionId", str)
"""New str type exclusively for accession IDs."""


class AnnotationRow(TypedDict):
    """Class with mandatory fields in cell-to-annotation mapping TSV."""

    pseudobulk_id: PseudobulkId
    cell_name: CellType
    cleaned_cell_name: CellType
    CL_id: CellType
    cell_description: CellType
    CL_term_name: CellType
    subsample: SampleId
    cleaned_subsample: SampleId
    cell_qualifier: NotRequired[CellType]


class UploadRow(TypedDict):
    """Class with fields of a row in a Portal upload config TSV."""

    aliases: str
    award: PortalId
    lab: PortalId
    derived_manually: NotRequired[bool]
    file_set: NotRequired[PortalId | Alias | AccessionId]
    file_set_type: NotRequired[str]
    file_size: NotRequired[int]
    file_format: NotRequired[str]
    file_format_type: NotRequired[str]
    content_type: NotRequired[str]
    merged: NotRequired[bool]
    md5sum: NotRequired[str]
    submitted_file_name: NotRequired[str]
    reference_files: NotRequired[str]
    analysis_step_version: NotRequired[PortalId]
    derived_from: NotRequired[str]
    file_format_specifications: NotRequired[str]
    document_type: NotRequired[str]
    description: NotRequired[str]
    attachment: NotRequired[str]
    cell_type: NotRequired[str]
    cell_qualifier: NotRequired[str]
    samples: NotRequired[str]
    input_file_sets: NotRequired[str]
    documents: NotRequired[str]
    normalized: NotRequired[bool]
    controlled_access: NotRequired[bool]


IgvfRecord = TypedDict(
    "IgvfRecord",
    {
        "@id": PortalId,
        "@type": list[str],
        "accession": AccessionId,
        "aliases": list[Alias],
        "input_for": NotRequired[list[PortalId]],
        "input_file_sets": list["IgvfRecord"],
        "file_set": NotRequired["IgvfRecord" | PortalId],
        "file_set_type": NotRequired["str"],
        "files": list["IgvfRecord"],
        "content_type": str,
        "file_format": NotRequired["str"],
        "file_format_type": NotRequired["str"],
        "controlled_access": NotRequired[bool],
        "lab": NotRequired["IgvfRecord"],
        "s3_uri": NotRequired[str],
        "href": str,
        "submitted_file_name": str,
        "submitted_files_timestamp": NotRequired[str],
        "status": str,
        "audit": dict[str, object],
        "validation_error_detail": NotRequired[str],
        "reference_files": list["IgvfRecord"] | list["PortalId"],
        "assembly": str,
        "term_name": NotRequired[str],
        "md5sum": NotRequired[str],
        "preferred_assay_titles": NotRequired[list[str]],
        "summary": NotRequired[str],
        "uniform_pipeline_status": NotRequired[str],
        "upload_status": NotRequired[str],
    },
)


@dataclasses.dataclass(slots=True, frozen=True, kw_only=True)
class AnnotationAccessions:
    """Class for holding input accession IDs."""

    analysis_set_accession: AccessionId
    cell_name: CellType
    subsample: SampleId
    matrix_file_accession: AccessionId | None = None
    fragments_file_accession: AccessionId | None = None

    @classmethod
    def from_csv_row(cls, row: dict[str, str]) -> AnnotationAccessions:
        """Build from a CSV row, raising ValueError if a required column is missing."""
        analysis_set_accession = row.get("analysis_set_accession")
        if analysis_set_accession is None:
            raise ValueError("Must specify analysis_set_accession")
        cell_name = row.get("cell_name")
        if cell_name is None:
            raise ValueError("Must specify cell_name")
        subsample = row.get("subsample")
        if subsample is None:
            raise ValueError("Must specify subsample")
        return AnnotationAccessions(
            analysis_set_accession=AccessionId(analysis_set_accession),
            cell_name=CellType(cell_name),
            subsample=SampleId(subsample),
            matrix_file_accession=_optional_accession(row.get("matrix_file_accession")),
            fragments_file_accession=_optional_accession(row.get("fragments_file_accession")),
        )


def _optional_accession(value: str | None) -> AccessionId | None:
    """Get an accession from a metadata cell, or None if the column is absent or the cell is blank.

    NOTE: csv.DictReader reads a blank cell as "", which is not None: it would be taken as a file
    accession that was named, and looking it up fetches some other record (e.g. the Portal's home
    page) rather than the analysis set's own file.
    """
    if value is None or not value.strip():
        return None
    return AccessionId(value.strip())


PseudobulkTrackerRow = TypedDict(
    "PseudobulkTrackerRow",
    {
        "principal analysis set accession": str,
        "annotation file accession": str,
        "lab": str,
        "pseudobulking status": str,
        "processed date": str,
        "missing annotations columns": str,
        "uniform pipeline status": str,
    },
)


class GeneInfoRow(TypedDict):
    """Class with fields of a row in a gene info table."""

    gene_id: str
    gene_name: str
    mt: bool
    ribo: bool


class ChangeLogRow(TypedDict):
    """Class with fields of a row in the log of records that register created or changed."""

    accession: str
    file_set_accession: str
    file_name: str
    new: Literal["true", "false"]


class TssRow(TypedDict):
    """Class with fields of a row in a transcription start site (TSS) table."""

    gene: str
    transcript: str
    chro: str
    TSS: int
    strand: Literal["+", "-"]


class RecordNotFound(ValueError):  # noqa: N818 - public name used by callers
    """Subclass of ValueError for specific checks that a record was not found."""

    pass
