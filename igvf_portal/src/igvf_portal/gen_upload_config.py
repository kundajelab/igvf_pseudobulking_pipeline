import dataclasses
from collections import defaultdict
from collections.abc import (
    Iterable,
    Iterator,
    Mapping,
)
from functools import cached_property
from pathlib import Path
from types import MappingProxyType
from typing import Final, cast, overload

from igvf_portal import VERSION, utils
from igvf_portal.connection import PConnection, local_accession
from igvf_portal.enums import (
    AnalysisStep,
    ContentType,
    OutputCategory,
)
from igvf_portal.parallel_logger import ParallelLogger
from igvf_portal.types import (
    AccessionId,
    Alias,
    AnnotationAccessions,
    AnnotationRow,
    IgvfRecord,
    PortalId,
    PseudobulkId,
)

DEFAULT_LAB: Final[PortalId] = PortalId("/labs/anshul-kundaje/")
DEFAULT_AWARD: Final[PortalId] = PortalId("/awards/HG012069/")


@dataclasses.dataclass(frozen=True, kw_only=True)
class GenUploadConfig:
    """Class for holding config info for gen_upload_script."""

    basedir: Path
    input_file_sets: str | None
    connection: PConnection
    compute_md5: bool = True
    dry_run: bool = True
    lab: PortalId = DEFAULT_LAB
    award: PortalId = DEFAULT_AWARD
    file_set_type: str = "gene expression pseudobulk"
    alias_prefix: str = "anshul-kundaje"
    metadata_path: Path | None = None
    annotations_path: Path | None = None
    logger: ParallelLogger
    _content_accessions: dict[
        tuple[AccessionId | PortalId, ContentType, bool], set[AccessionId]
    ] = dataclasses.field(default_factory=dict)
    step_1_aliases: defaultdict[Alias, list[Alias]] = dataclasses.field(
        default_factory=lambda: defaultdict(list)
    )
    step_2_aliases: defaultdict[Alias, list[Alias]] = dataclasses.field(
        default_factory=lambda: defaultdict(list)
    )
    step_3_aliases: defaultdict[Alias, list[Alias]] = dataclasses.field(
        default_factory=lambda: defaultdict(list)
    )

    def lookup_record[T: AccessionId | Alias | PortalId](
        self,
        key: T | Iterable[T],
        database: bool | None = None,
        ignore404: bool = True,
        frame: str | None = None,
        cache_negative: bool = False,
    ) -> IgvfRecord:
        """Convenience method to lookup record within GenUploadConfig.

        Args are passed through to PConnection.lookup_record.
        """
        return self.connection.lookup_record(
            key,
            database=database,
            ignore404=ignore404,
            frame=frame,
            cache_negative=cache_negative,
        )

    def _lookup_analysis_step_version(self, analysis_step: AnalysisStep) -> PortalId:
        """Get aliases for the requested AnalysisStepVersion."""
        step_record = cast(dict[str, object], self.lookup_record(analysis_step.value))
        for version_dict in cast(list[dict[str, object]], step_record["analysis_step_versions"]):
            for software_versions in cast(list[dict[str, str]], version_dict["software_versions"]):
                if software_versions["name"] == f"igvf_pseudobulking_pipeline-v{VERSION}":
                    version_id = cast(Alias, version_dict["@id"])
                    return self.lookup_record(version_id, frame="object")["@id"]
        raise ValueError(
            f"Unable to find version of analysis step {analysis_step} for "
            f"'igvf_pseudobulking_pipeline-v{VERSION}'"
        )

    @overload
    def _ensure_accession(self, obj_id: None) -> None: ...

    @overload
    def _ensure_accession(self, obj_id: AccessionId | PortalId | Alias) -> AccessionId: ...

    def _ensure_accession(
        self, obj_id: AccessionId | PortalId | Alias | None
    ) -> AccessionId | None:
        """Ensure that an object ID is an AccessionId (or None)."""
        return (
            None
            if obj_id is None
            else local_accession(obj_id)
            or self.connection.lookup_record(obj_id, frame="object")["accession"]
        )

    def _ensure_accession_ids(
        self, annotation_accessions: AnnotationAccessions
    ) -> AnnotationAccessions:
        """Ensure that all the IDs in AnnotationAccessions are AccessionIds."""
        return AnnotationAccessions(
            analysis_set_accession=self._ensure_accession(
                annotation_accessions.analysis_set_accession
            ),
            cell_name=annotation_accessions.cell_name,
            subsample=annotation_accessions.subsample,
            matrix_file_accession=self._ensure_accession(
                annotation_accessions.matrix_file_accession
            ),
            fragments_file_accession=self._ensure_accession(
                annotation_accessions.fragments_file_accession
            ),
        )

    @cached_property
    def input_accessions(self) -> frozenset[AnnotationAccessions] | None:
        """Get AnnotationAccessions objects from input metadata TSV."""
        if self.metadata_path is None:
            return None
        return frozenset(
            self._ensure_accession_ids(AnnotationAccessions.from_csv_row(row))
            for row in utils.iter_csv_rows(
                csv_path=self.metadata_path,
                required_columns=("analysis_set_accession",),
            )
        )

    @cached_property
    def filled_input_accessions(self) -> frozenset[AnnotationAccessions] | None:
        """Get input_accessions, then fill out matrix and fragment accessions if they are None."""
        if self.input_accessions is None:
            return None

        def _fill(_ia: AnnotationAccessions, _c: ContentType) -> AccessionId | None:
            _id = self._get_content_type_accession(_ia, _c, check_input_for=False)
            if len(_id) == 0:
                return None
            elif len(_id) == 1:
                return next(iter(_id))
            else:
                raise ValueError(
                    f"Got multiple files of type {_c} for analysis set {_ia.analysis_set_accession}"
                )

        return frozenset(
            AnnotationAccessions(
                analysis_set_accession=ia.analysis_set_accession,
                cell_name=ia.cell_name,
                subsample=ia.subsample,
                matrix_file_accession=_fill(ia, ContentType.MATRIX),
                fragments_file_accession=_fill(ia, ContentType.FRAGMENTS),
            )
            for ia in self.input_accessions
        )

    @cached_property
    def annotations(self) -> Mapping[PseudobulkId, AnnotationRow]:
        """Load pseudobulk annotations TSV and return map from pseudobulk ID to annotations row."""
        # get the fields, keeping only those in AnnotationRow. All of them are str at runtime
        # (the annotations are NewType or NotRequired[NewType], which cannot be called to cast)
        fields = frozenset(AnnotationRow.__annotations__)
        annotations_path = (
            self.basedir / "cell_name_to_annotation_mapping.tsv"
            if self.annotations_path is None
            else self.annotations_path
        )
        if not annotations_path.exists():
            raise ValueError(f"Annotations path '{annotations_path}' does not exist.")

        def _cast_to_annotations() -> Iterator[AnnotationRow]:
            """Yield the rows of the annotations files as AnnotationRow objects."""
            for row in utils.iter_csv_rows(
                annotations_path, required_columns=AnnotationRow.__required_keys__
            ):
                yield cast(
                    AnnotationRow,
                    {name: value for name, value in row.items() if name in fields},
                )

        # return lookup dict with keys = pseudobulk ID and values being AnnotationsRows
        annotations = MappingProxyType(
            {
                annotations_row["pseudobulk_id"]: annotations_row
                for annotations_row in _cast_to_annotations()
            }
        )
        self.logger.info(f"Found {len(annotations)} psuedobulk annotations.")
        return annotations

    def _lookup_content_accessions(
        self,
        analysis_set_accession: AccessionId | PortalId,
        content_type: ContentType,
        check_input_for: bool = True,
    ) -> set[AccessionId]:
        """Query portal for all input files to specified analysis set of specified ContentType.

        If there are no such files and check_input_for is True, check intermediate analysis sets.
        """
        key = (analysis_set_accession, content_type, check_input_for)
        if key in self._content_accessions:
            return self._content_accessions[key]
        file_accessions = {
            input_file["accession"]
            for input_file in self.lookup_record(analysis_set_accession)["files"]
            if content_type.is_wanted(input_file)
        }
        if check_input_for and len(file_accessions) == 0:
            # didn't find any references for this analysis set, find references for analysis sets
            # listed in "input_for"
            input_for = self.lookup_record(analysis_set_accession).get("input_for", None)
            if input_for is not None:
                file_accessions = {
                    ref
                    for input_for_accession in self.lookup_record(analysis_set_accession)[
                        "input_for"
                    ]
                    for ref in self._lookup_content_accessions(
                        input_for_accession, content_type=content_type
                    )
                }
        if len(file_accessions) == 0:
            self.logger.warning(
                f"Analysis set {analysis_set_accession} had no files of type {content_type.value}"
            )
        self._content_accessions[key] = file_accessions
        return file_accessions

    def _get_content_type_accession(
        self,
        input_accession: AnnotationAccessions,
        content_type: ContentType,
        check_input_for: bool = True,
    ) -> set[AccessionId]:
        """For a given AnnotationAccessions, get the input files of the requested ContentType."""
        match content_type:
            case ContentType.FRAGMENTS:
                accession_id = input_accession.fragments_file_accession
            case ContentType.MATRIX:
                accession_id = input_accession.matrix_file_accession
            case _:
                accession_id = None
        if accession_id is None:
            # Not explicitly supplied in the input metadata file, look it up from the AnalysisSet
            return self._lookup_content_accessions(
                input_accession.analysis_set_accession,
                content_type=content_type,
                check_input_for=check_input_for,
            )
        else:
            return {accession_id}

    def _get_all_content_type_accessions(self, content_type: ContentType) -> set[AccessionId]:
        """Get all input files of the requested ContentType, preferring AnnotationAccessions."""
        if self.input_accessions is None:
            # lookup via file_sets, but this should only happen if metadata is not available, which
            # shouldn't be the case in pipeline
            return {
                fragment_accession
                for file_set in self.file_sets
                for fragment_accession in self._lookup_content_accessions(
                    self.lookup_record(file_set)["accession"], content_type=content_type
                )
            }
        else:
            # use metadata to get the actual accession info. We should get the right accessions this
            # way.
            return {
                accession
                for input_accession in self.input_accessions
                for accession in self._get_content_type_accession(
                    input_accession=input_accession, content_type=content_type
                )
            }

    @cached_property
    def fragment_accessions(self) -> set[AccessionId]:
        """Get set of unique AccessionIds for input fragments files used by the pipeline."""
        return self._get_all_content_type_accessions(content_type=ContentType.FRAGMENTS)

    @cached_property
    def matrix_accessions(self) -> set[AccessionId]:
        """Get set of unique AccessionIds for input matrix files used by the pipeline."""
        return self._get_all_content_type_accessions(content_type=ContentType.MATRIX)

    def _lookup_aligned_refs(self, accession: AccessionId) -> list[PortalId]:
        """Get reference files for an aligned file (e.g. matrix or fragments file) accession ID."""
        try:
            return [
                rec if isinstance(rec, str) else rec["@id"]
                for rec in self.lookup_record(accession, frame="object")["reference_files"]
            ]
        except KeyError as key_error:
            raise ValueError(f"{accession} has no 'reference_files'") from key_error

    @cached_property
    def reference_ids(self) -> set[PortalId]:
        """Get set of reference accession IDs used by aligned input files."""
        return {
            ref_id
            for input_set in (self.fragment_accessions, self.matrix_accessions)
            for aligned_accession in input_set
            for ref_id in self._lookup_aligned_refs(aligned_accession)
        }

    @cached_property
    def reference_files(self) -> str:
        """Get comma-separated set of unique reference files used by inputs."""
        return ",".join(self.reference_ids)

    @cached_property
    def assemblies(self) -> tuple[str, ...]:
        """Lookup assembly used in principal analyses."""
        assemblies = {
            self.lookup_record(reference_file, frame="object")["assembly"]
            for reference_file in self.reference_ids
        }
        return tuple(sorted(assemblies))

    @cached_property
    def controlled_access(self) -> bool:
        """Determine if the input set is controlled access."""
        return any(
            self.lookup_record(file_set).get("controlled_access", False)
            for file_set in self.file_sets
        )

    @cached_property
    def annotations_file_accession(self) -> AccessionId | None:
        """Get the accession ID for the annotations file, or None if it cannot be determined."""
        annotations_files: list[IgvfRecord] = [
            file_record
            for file_set in self.file_sets
            for file_record in self.lookup_record(file_set)["files"]
            if file_record["content_type"] == "cell annotations"
        ]
        if self.metadata_path is not None:
            annotations_md5sum = utils.md5sum(self.metadata_path)
            annotations_files = [
                record for record in annotations_files if record["md5sum"] == annotations_md5sum
            ]
        record_accessions: set[AccessionId] = {record["accession"] for record in annotations_files}
        if len(record_accessions) == 1:
            annotations_record = self.lookup_record(record_accessions.pop(), frame="object")
            return annotations_record["accession"]
        else:
            self.logger.warning(
                f"Unable to determine annotations file, got {len(record_accessions)} possible "
                "accession IDs."
            )
            return None

    @cached_property
    def annotations_file_id(self) -> PortalId | None:
        """Get a single alias for the annotations file, or None if it cannot be determined."""
        annotations_accession = self.annotations_file_accession
        if annotations_accession is not None:
            annotations_record = self.lookup_record(annotations_accession, frame="object")
            return annotations_record["@id"]

    @cached_property
    def analysis_step_versions(self) -> dict[AnalysisStep, PortalId]:
        """Get map from AnalysisStep to list of aliases for AnalysisStepVersion."""
        return {
            analysis_step: self._lookup_analysis_step_version(analysis_step)
            for analysis_step in AnalysisStep
        }

    @cached_property
    def input_fragments_portal_ids(self) -> list[PortalId]:
        """Get list of Aliases to fragments files used by the pipeline."""
        return sorted(
            {
                self.lookup_record(fragments_accession, frame="object")["@id"]
                for fragments_accession in self.fragment_accessions
            }
        )

    @cached_property
    def input_matrices_portal_ids(self) -> list[PortalId]:
        """Get list of Aliases to matrix files used by the pipeline."""
        return sorted(
            {
                self.lookup_record(matrix_accession, frame="object")["@id"]
                for matrix_accession in self.matrix_accessions
            }
        )

    def _collect_portal_ids_by_file_set(
        self, portal_ids: Iterable[PortalId]
    ) -> MappingProxyType[PortalId, frozenset[PortalId]]:
        """Collect input PortalIds into mapping from input file_set to sorted input IDs."""
        fileset_ids: defaultdict[PortalId, set[PortalId]] = defaultdict(set)
        for portal_id in portal_ids:
            # in the object frame a link is the linked record's @id
            file_set_id = cast(PortalId, self.lookup_record(portal_id, frame="object")["file_set"])
            fileset_ids[file_set_id].add(portal_id)
        return MappingProxyType({k: frozenset(v) for k, v in fileset_ids.items()})

    @cached_property
    def file_set_fragments_portal_ids(self) -> Mapping[PortalId, frozenset[PortalId]]:
        """Get mapping from input file_set ID to set of input fragments IDs."""
        return self._collect_portal_ids_by_file_set(self.input_fragments_portal_ids)

    @cached_property
    def file_set_matrices_portal_ids(self) -> Mapping[PortalId, frozenset[PortalId]]:
        """Get mapping from input file_set ID to set of input matrix IDs."""
        return self._collect_portal_ids_by_file_set(self.input_matrices_portal_ids)

    def _pseudobulk_input_ids(
        self, annotations_row: AnnotationRow, content_type: ContentType
    ) -> set[PortalId]:
        """Get the Portal IDs of the matrix or fragments files a pseudobulk was made from.

        With metadata, these are the files of the metadata rows for the pseudobulk's cell_name and
        subsample. Without it, they are the pipeline's input files hosted in the pseudobulk's input
        file sets.
        NOTE: with metadata, the input file sets must not be used: a file named in the metadata may
        be hosted in a file set that also hosts another row's files, which would then be included.
        """
        if self.filled_input_accessions is None:
            file_set_portal_ids = (
                self.file_set_fragments_portal_ids
                if content_type == ContentType.FRAGMENTS
                else self.file_set_matrices_portal_ids
            )
            return {
                portal_id
                for file_set in self.get_input_file_sets(annotations_row)
                for portal_id in file_set_portal_ids.get(file_set, [])
            }
        return {
            self.lookup_record(accession, frame="object")["@id"]
            for row in self.filled_input_accessions
            if row.cell_name == annotations_row["cell_name"]
            and row.subsample == annotations_row["subsample"]
            for accession in (
                row.fragments_file_accession
                if content_type == ContentType.FRAGMENTS
                else row.matrix_file_accession,
            )
            if accession is not None
        }

    def derived_from(
        self,
        analysis_step: AnalysisStep,
        output_category: OutputCategory,
        file_set_alias: Alias,
        upload_path: Path,
    ) -> list[PortalId] | list[Alias]:
        """Get list of aliases to files that this data is derived from.

        Args:
            analysis_step: Analysis step that produced the data.
            output_category: Which kind of file is being uploaded.
            file_set_alias: Alias of the file set that this data is part of.
            upload_path: Path to the file being uploaded.

        Returns:
            Sorted Portal IDs or aliases of the files this data is derived from.
        """
        annotations_id_list: frozenset[PortalId] = frozenset(
            {} if self.annotations_file_id is None else {self.annotations_file_id}
        )

        match analysis_step, output_category:
            case AnalysisStep.PSEUDOBULK_ATAC_SEQ, OutputCategory.PSEUDOBULK:
                annotations_row = self.get_annotations_row(pseudobulk_path=upload_path)
                input_ids = self._pseudobulk_input_ids(annotations_row, ContentType.FRAGMENTS)
                derived_from_ids = sorted(input_ids | annotations_id_list)
            case AnalysisStep.PSEUDOBULK_RNA_SEQ, OutputCategory.PSEUDOBULK:
                annotations_row = self.get_annotations_row(pseudobulk_path=upload_path)
                input_ids = self._pseudobulk_input_ids(annotations_row, ContentType.MATRIX)
                derived_from_ids = sorted(input_ids | annotations_id_list)
            case AnalysisStep.PEAK_CALLING, OutputCategory.PSEUDOBULK:
                # peak calling depends on all the ATAC_SEQ pseudobulks in the same pseudobulk file
                # set
                derived_from_ids = sorted(set(self.step_1_aliases[file_set_alias]))
            case AnalysisStep.QC, OutputCategory.PSEUDOBULK:
                # pseudobulk QC depends on all the primary pseudobulk files in the same pseudobulk
                # file set
                derived_from_ids = sorted(
                    {
                        alias
                        for step_aliases in (
                            self.step_1_aliases,
                            self.step_2_aliases,
                            self.step_3_aliases,
                        )
                        for alias in step_aliases[file_set_alias]
                    }
                )
            case AnalysisStep.QC, OutputCategory.INTERMEDIATE:
                # this is an accession QC file,  only take the derived_from_ids that are in the
                # input accession
                analysis_set_accession = AccessionId(upload_path.name.split("_", 1)[0])
                annotation_accessions = (
                    None
                    if self.filled_input_accessions is None
                    else next(
                        (
                            row
                            for row in self.filled_input_accessions
                            if row.analysis_set_accession == analysis_set_accession
                        ),
                        None,
                    )
                )
                if annotation_accessions is None:
                    analysis_set_id = self.lookup_record(analysis_set_accession, frame="object")[
                        "@id"
                    ]
                    aligned_ids = {
                        input_id
                        for input_ids in (
                            self.input_matrices_portal_ids,
                            self.input_fragments_portal_ids,
                        )
                        if input_ids is not None
                        for input_id in input_ids
                        if self.lookup_record(input_id, frame="object")["file_set"]
                        == analysis_set_id
                    }
                else:
                    aligned_ids = {
                        self.lookup_record(_id, frame="object")["@id"]
                        for _id in (
                            annotation_accessions.matrix_file_accession,
                            annotation_accessions.fragments_file_accession,
                        )
                        if _id is not None
                    }
                derived_from_ids = sorted(aligned_ids | annotations_id_list)

            case AnalysisStep.QC, OutputCategory.PRINCIPAL:
                derived_from_ids = sorted(
                    {
                        input_id
                        for input_ids in (
                            self.input_fragments_portal_ids,
                            self.input_matrices_portal_ids,
                            annotations_id_list,
                        )
                        if input_ids is not None
                        for input_id in input_ids
                    }
                )
            case _:
                raise ValueError(
                    f"Invalid combination of AnalysisStep {analysis_step} and OutputCategory "
                    f"{output_category}."
                )
        if derived_from_ids is None or len(derived_from_ids) == 0:
            raise ValueError(
                f"Unable to find derived_from for {upload_path} in {analysis_step} from file set "
                f"{file_set_alias}"
            )
        return derived_from_ids

    @cached_property
    def file_sets(self) -> list[PortalId]:
        """Return accession IDs of principal analyses for these data."""
        if self.input_file_sets is None or len(self.input_file_sets) == 0:
            return sorted(self._infer_input_file_sets())
        else:
            return sorted(
                self.lookup_record(Alias(file_set))["@id"]
                for file_set in self.input_file_sets.split(",")
            )

    def get_input_file_sets(self, annotations_row: AnnotationRow) -> Iterator[PortalId]:
        """Return Portal IDs of input file_sets for a given pseudobulk.

        With metadata, these are the file sets hosting the files the pseudobulk is derived from:
        its matrix and fragments files and the annotations file.
        """
        if self.input_accessions is None:
            for file_set in self.file_sets:
                yield file_set
                for input_file_set in self.lookup_record(file_set).get("input_file_sets", []):
                    if input_file_set.get("file_set_type", "") == "intermediate analysis":
                        yield input_file_set["@id"]
        else:
            # The file sets hosting the matrix and fragments files the pseudobulk is derived from.
            # NOTE: the row's analysis set is not yielded for itself: when its files are named in
            # the metadata and hosted elsewhere, the pseudobulk uses nothing from it, and the Portal
            # audits it as an unexpected input file set.
            for row in self.filled_input_accessions or ():
                if (
                    row.cell_name == annotations_row["cell_name"]
                    and row.subsample == annotations_row["subsample"]
                ):
                    for accession in (row.matrix_file_accession, row.fragments_file_accession):
                        if accession is not None:
                            # in the object frame a link is the linked record's @id
                            yield cast(
                                PortalId,
                                self.lookup_record(accession, frame="object")["file_set"],
                            )
        if self.annotations_file_accession is not None:
            yield cast(
                PortalId,
                self.lookup_record(self.annotations_file_accession, frame="object")["file_set"],
            )

    def _infer_input_file_sets(self) -> set[PortalId]:
        """Use the IGVF portal to look up parent file sets.

        If they do not exist, use the provided intermediate file sets.
        """
        intermediate_path = self.basedir / "analysis_accession_qc_reports"
        intermediate_accessions = (
            {
                AccessionId(_p.name.split("_per_cell_qc.tsv.gz", 1)[0])
                for _p in intermediate_path.glob("*_per_cell_qc.tsv.gz")
            }
            if self.input_accessions is None
            else {
                input_accession.analysis_set_accession for input_accession in self.input_accessions
            }
        )
        return self.connection.infer_principal_accessions(intermediate_accessions)

    def get_annotations_row(self, pseudobulk_path: Path) -> AnnotationRow:
        """Get the annotations row for the pseudobulk folder from cell-name-to-annotations TSV."""
        pseudobulk_id = PseudobulkId(
            (pseudobulk_path if pseudobulk_path.is_dir() else pseudobulk_path.parent).name
        )
        return self.annotations[pseudobulk_id]

    def report_pseudobulk_match(self, pseudobulk_dir: Path) -> None:
        """Report bidirectional match between pseudobulk folders and annotations."""
        folder_ids: set[PseudobulkId] = {
            PseudobulkId(_folder.name) for _folder in utils.iter_pseudobulk_dirs(pseudobulk_dir)
        }
        annotation_ids: set[PseudobulkId] = set(self.annotations.keys())

        only_in_folders = folder_ids - annotation_ids  # folders with no lookup entry
        only_in_annotations = annotation_ids - folder_ids  # lookup rows never used by a folder

        self.logger.info("── Cell type match report ──")
        self.logger.info(
            f"  Folders: {len(folder_ids)} distinct pseudobulks | "
            f"Annotation: {len(annotation_ids)} entries"
        )

        if len(only_in_folders) > 0:
            self.logger.error(
                f"  ⚠️  In folders but NOT in annotations ({len(only_in_folders)}) "
                f"-> will cause failures: {sorted(only_in_folders)}"
            )
        if len(only_in_annotations) > 0:
            self.logger.warning(
                f"  ⚠️  In annotations but NOT in any folder ({len(only_in_annotations)}) "
                f"-> unused annotation pseudobulk IDs: {sorted(only_in_annotations)}"
            )
        if len(only_in_folders) == len(only_in_annotations) == 0:
            self.logger.info(
                f"  ✓ Perfect match: all {len(folder_ids)} cell types matched in both directions."
            )

    def md5sum(self, filepath: Path, chunk_size: int = 2**20) -> str:
        """Compute and md5sum if requested, otherwise return empty string."""
        if self.compute_md5:
            self.logger.info(f"Computing md5 for {filepath}")
            return utils.md5sum(filepath=filepath, chunk_size=chunk_size)
        return ""
