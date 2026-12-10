import pytest

from igvf_portal.types import AnnotationAccessions


def _row(**file_accessions: str) -> dict[str, str]:
    return {
        "analysis_set_accession": "IGVFDS0000AAAA",
        "cell_name": "T_cell",
        "subsample": "IGVFSM0000AAAA",
        **file_accessions,
    }


@pytest.mark.parametrize(
    ("file_accessions", "expected_matrix", "expected_fragments"),
    [
        # columns absent
        ({}, None, None),
        # blank cells, as csv.DictReader reads them, must not count as named files
        ({"matrix_file_accession": "", "fragments_file_accession": " "}, None, None),
        (
            {"matrix_file_accession": "", "fragments_file_accession": " IGVFFI0000FFFF "},
            None,
            "IGVFFI0000FFFF",
        ),
        (
            {
                "matrix_file_accession": "IGVFFI0000MMMM",
                "fragments_file_accession": "IGVFFI0000FFFF",
            },
            "IGVFFI0000MMMM",
            "IGVFFI0000FFFF",
        ),
    ],
)
def test_annotation_accessions_from_csv_row(
    file_accessions: dict[str, str], expected_matrix: str | None, expected_fragments: str | None
) -> None:
    accessions = AnnotationAccessions.from_csv_row(_row(**file_accessions))
    assert accessions.matrix_file_accession == expected_matrix
    assert accessions.fragments_file_accession == expected_fragments
