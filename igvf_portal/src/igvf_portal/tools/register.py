import csv
import json
import logging
import re
import time
from collections.abc import Iterable, Iterator, Mapping
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import local
from typing import Final, cast

import igvf_utils.utils as iuu
import requests
from igvf_utils.profiles import IgvfSchema, Profiles

import igvf_portal.register_config as config_defaults
from igvf_portal import utils
from igvf_portal.connection import PConnection
from igvf_portal.constants import VERSION
from igvf_portal.enums import Concurrency, IgvfMode, LogLevel
from igvf_portal.register_config import RegisterConfig
from igvf_portal.types import ChangeLogRow

_STR_REGEX: Final[re.Pattern] = re.compile(r'\'|"')

_THREAD_LOCAL_DATA: local = local()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-

###
# © 2018 The Board of Trustees of the Leland Stanford Junior University
# Nathaniel Watson
# nathankw@stanford.edu
###

"""
Given a tab-delimited, JSON, or JSONL input file containing one or more records belonging to one
of the profiles listed on the IGVF Portal (such as https://staging.igvf.org/profiles/document.json),
either POSTS or PATCHES the records. The default is to POST each record; to PATCH instead, see
the ``--patch`` option.

When POSTING file records, the md5sum of each file will be calculated for you if you haven't
already provided the `md5sum` property. Then, after the POST operation completes, the actual file
will be uploaded to AWS S3. In order for this to work, you must set the `submitted_file_name`
property to the full, local path to your file to upload. Alternatively, you can set
`submitted_file_name` to and existing S3 object, i.e. s3://mybucket/reads.fastq.

Note that there is a special 'trick' defined in the ``igvf_utils.connection.Connection()``
class that can be taken advantage of to simplify submission under certain profiles.
It concerns the `attachment` property in any profile that employs it, such as the `document`
profile.  The trick works as follows: instead of constructing the `attachment` propery object
value as defined in the schema, simply use a single-key object of the following format::

  {"path": "/path/to/myfile"}

and the `attachment` object will be constructed for you.

|
"""


RECORD_ID_FIELD = "record_id"
"""RECORD_ID_FIELD is a special field that won't be skipped in the create_payload() function.
It is used when patching objects to indicate the identifier of the record to patch.
"""

type _RegisteredRecord = tuple[str, ChangeLogRow | None]
"""The identifier of a registered record, and the change to log for it, if any."""


def _init_worker(register_config: RegisterConfig, profiles: Profiles) -> None:
    """Initialize the register config and connection for a worker thread.

    The connection shares the profiles that the main thread fetched, so the workers don't each
    fetch them again, and use the schemas whose properties are already loaded.
    """
    _THREAD_LOCAL_DATA.register_config = register_config
    connection = register_config.new_connection
    connection.use_profiles(profiles)
    _THREAD_LOCAL_DATA.connection = connection


def _check_valid_json(prop: str, val: str, line_number: int) -> object:
    """Runs json.loads(val) to ensure valid JSON.

    Args:
        val: str. A string load as JSON.
        prop: str. Name of the schema property/field that stores the passed in val.
        line_number: int. The line number from the input file that is currently being processed.

    Raises:
        ValueError: The input is malformed JSON.
    """
    # Don't try to break down the individual pieces of a nested object. That will be too complex for
    # this script, and will also be too complex for the end user to try and represent in some
    # flattened way. Thus, require the end user to supply proper JSON for a nested object.
    json_val = json.loads(val)
    if isinstance(json_val, list):
        for item in json_val:
            if not isinstance(item, dict):
                raise ValueError(f"Error: Invalid JSON in field '{prop}', row '{line_number}'")
    return json_val


def _typecast(
    field_name: str, value: str, data_type: str, line_num: int
) -> int | float | bool | str:
    """Converts the value to the specified data type.

    Used to convert string representations of integers in the input file to integers, and string
    representations of booleans to booleans.

    Args:
        field_name: The name of the field in the input file whose value is being potentially
            typecast. Used only in error messages.
        value: The value to potentially typecast.
        data_type: Specifies the data type of field_name as indicated in the IGVF profile.
        line_num: The current line number in the input file. Used only in error messages.
    """
    match data_type:
        case "integer":
            return int(value)
        case "number":
            # JSON Schema says that a number can by any numeric type.
            # First check if integer, if not, treat as float.
            try:
                return int(value)
            except ValueError:
                # This will be raised if trying to convert a string representation of a float to an
                # int.
                return float(value)
        case "boolean":
            value = value.lower()
            if value not in ["true", "false"]:
                raise ValueError(
                    f"Can't convert value '{value}' in field '{field_name}' on line {line_num} to "
                    f"data type '{data_type}'."
                )
            return value == "true"
        case _:
            return value


def _get_field_val(field: str, val: str, schema: IgvfSchema, line_number: int) -> object | None:
    """Get value for payload field from input str representation."""
    if len(val) == 0:
        return None
    if field == RECORD_ID_FIELD:
        return val
    field_schema = schema.get_property_from_name(field).schema
    match field_schema["type"]:
        case "object":
            # Must be proper JSON
            return _check_valid_json(field, val, line_number)
        case "array":
            item_val_type = field_schema["items"]["type"]
            if item_val_type == "object":
                # Must be valid JSON
                # Check if user supplied optional JSON array literal. If not, I'll add it.
                if not val.startswith("["):
                    val = "[" + val
                if not val.endswith("]"):
                    val += "]"
                return _check_valid_json(field, val, line_number)
            else:
                # User is allowed to enter values in string literals. I'll remove them if I find
                # them, since I'm splitting on the ',' to create a list of strings anyway:
                val = _STR_REGEX.sub("", val)
                # Remove optional JSON array literal since I'm tokenizing and then converting
                # to an array regardless.
                if val.startswith("["):
                    val = val[1:]
                if val.endswith("]"):
                    val = val[:-1]
                val_list = [x.strip() for x in val.split(",")]
                # Type cast tokens if need be, i.e. to integers:
                return [
                    _typecast(
                        field_name=field,
                        value=x,
                        data_type=item_val_type,
                        line_num=line_number,
                    )
                    for x in val_list
                    if x
                ]
        case _ as schema_val_type:  # schema type not object or array
            return _typecast(
                field_name=field,
                value=val,
                data_type=schema_val_type,
                line_num=line_number,
            )


def _iter_payloads(
    schema: IgvfSchema, infile: Path, drop_extra_fields: bool
) -> Iterator[dict[str, object]]:
    match infile.suffixes:
        case [*_parts, ".tsv"] | [*_parts, ".tsv", ".gz"]:
            return _iter_payloads_from_tsv(
                schema=schema, tsv=infile, drop_extra_fields=drop_extra_fields
            )
        case [*_parts, ".json"]:
            return _iter_payloads_from_json(
                schema=schema, json=infile, drop_extra_fields=drop_extra_fields
            )
        case _:
            raise ValueError(f"Unknown payload specification format: {infile}")


def _iter_payloads_from_tsv(
    schema: IgvfSchema, tsv: Path, drop_extra_fields: bool
) -> Iterator[dict[str, object]]:
    """Generates the payload for each row in 'infile'.

    Args:
        schema: IgvfSchema. The schema of the objects to be submitted.
        tsv: Path to input file.
        drop_extra_fields: if extra fields not in the schema are specified, drop them instead of
          raising an exception

    Yields:
        dict. The payload that can be used to either register or patch the metadata for each row.
    """
    # Fetch the schema from the IGVF Portal so we can set attr values to the
    # right type when generating the payload (dict).
    schema_allowed_props: frozenset[str] = frozenset(
        {prop.name for prop in schema.properties}
    ).union({RECORD_ID_FIELD})
    with utils.maybe_gzipped(tsv, "r") as f_in:
        reader = csv.DictReader(f_in, delimiter="\t", quoting=csv.QUOTE_NONE)
        if reader.fieldnames is None:
            raise ValueError(f"Unable to parse header of {tsv}")
        field_names: set[str] = set()
        for field in reader.fieldnames:
            if field.startswith("#"):  # non-schema field, don't use it
                continue
            if field in schema_allowed_props:
                field_names.add(field)
            elif not drop_extra_fields:
                raise ValueError(
                    f"Unknown field name '{field}', which is not registered as a property in the "
                    f"specified schema at {schema.name}."
                )

        for line_number, line in enumerate(reader, start=2):
            payload = {PConnection.PROFILE_KEY: schema.name}
            for field_name in field_names:
                val = _get_field_val(
                    field=field_name,
                    val=line[field_name].strip(),
                    line_number=line_number,
                    schema=schema,
                )
                if val is not None:
                    payload[field_name] = val

            yield payload


def _iter_json_objects(json_path: Path) -> Iterator[dict[str, object]]:
    """Yield successive JSON objects from JSON file with concatenated JSON objects."""
    with json_path.open("rt") as f_in:
        data = f_in.read()

    decoder = json.JSONDecoder()
    idx = 0
    while idx < len(data):
        # Skip whitespace between objects
        while idx < len(data) and data[idx].isspace():
            idx += 1
        if idx < len(data):
            obj, idx = decoder.raw_decode(data, idx)
            yield {k: _flatten_payload_value(v) for k, v in obj.items()}


def _flatten_payload_value(val: object) -> object:
    """Flatten structs to only include @id.

    In some retrieved records, the IGVF Portal expands links into structs including additional
    detail. This can cause resubmitting those same records to fail. So re-compact those links.
    """
    if isinstance(val, list):
        return [_flatten_payload_value(_x) for _x in val]
    elif isinstance(val, Mapping):
        _id = val.get("@id", None)
        return {_k: _flatten_payload_value(_v) for _k, _v in val.items()} if _id is None else _id
    return val


def _iter_payloads_from_json(
    schema: IgvfSchema, json: Path, drop_extra_fields: bool
) -> Iterator[dict[str, object]]:
    """Generates the payload for each dict in 'infile'.

    Args:
        schema: IgvfSchema. The schema of the objects to be submitted.
        json: Path to input file.
        drop_extra_fields: if extra fields not in the schema are specified, drop them instead of
          raising an exception

    Yields:
        dict. The payload that can be used to either register or patch the metadata for each row.
    """
    # Fetch the schema from the IGVF Portal so we can set attr values to the
    # right type when generating the payload (dict).
    schema_allowed_props: frozenset[str] = frozenset(
        {prop.name for prop in schema.properties}
    ).union({RECORD_ID_FIELD})
    for payload in _iter_json_objects(json):
        bad_keys = payload.keys() - schema_allowed_props
        if len(bad_keys) > 0:
            if drop_extra_fields:
                payload = {k: v for k, v in payload.items() if k not in bad_keys}
            else:
                raise ValueError(
                    f"Unknown field name(s) '{','.join(bad_keys)}', which are not registered as a"
                    f" property in the specified schema at {schema.name}."
                )
        payload[PConnection.PROFILE_KEY] = schema.name
        yield payload


def _remove_and_patch_payload(payload: dict[str, object]) -> _RegisteredRecord:
    """Execute the remove_and_patch function for the payload, with options from _REGISTER_CONFIG."""
    connection: PConnection = _THREAD_LOCAL_DATA.connection
    register_config: RegisterConfig = _THREAD_LOCAL_DATA.register_config
    record_id = payload.get(RECORD_ID_FIELD, False)
    if not record_id:
        raise ValueError(
            f"Can't patch payload {iuu.print_format_dict(payload)} since there isn't a "
            f"'{RECORD_ID_FIELD}' field indicating an identifier for the record to be PATCHED."
        )
    payload.pop(RECORD_ID_FIELD)
    payload.update({connection.IGVFID_KEY: record_id})

    connection.remove_and_patch(
        props=register_config.remove_properties,
        patch=payload,
        extend_array_values=not register_config.overwrite_array_values,
    )

    # a patch payload identifies its record by record_id, and need not have aliases. Changes are
    # not logged for patches.
    return cast(str, record_id), None


def _patch_payload(payload: dict[str, object]) -> _RegisteredRecord:
    """Execute the patch function for the payload, using options from _REGISTER_CONFIG."""
    connection: PConnection = _THREAD_LOCAL_DATA.connection
    register_config: RegisterConfig = _THREAD_LOCAL_DATA.register_config
    record_id = payload.get(RECORD_ID_FIELD, False)
    if not record_id:
        raise ValueError(
            f"Can't patch payload {iuu.print_format_dict(payload)} since there isn't a "
            f"'{RECORD_ID_FIELD}' field indicating an identifier for the record to be PATCHED."
        )
    payload.pop(RECORD_ID_FIELD)
    payload.update({connection.IGVFID_KEY: record_id})

    connection.patch(
        payload=payload, extend_array_values=not register_config.overwrite_array_values
    )

    # a patch payload identifies its record by record_id, and need not have aliases. Changes are
    # not logged for patches.
    return cast(str, record_id), None


def _post_payload(payload: dict[str, object]) -> _RegisteredRecord:
    """Execute the post function for the payload, using options from _REGISTER_CONFIG.

    Returns the record's first alias, and the change to log if the record was created, or if an
    existing record was changed.
    """
    connection: PConnection = _THREAD_LOCAL_DATA.connection
    register_config: RegisterConfig = _THREAD_LOCAL_DATA.register_config
    # NOTE: post copies the payload, but read these first so as not to depend on that.
    alias = cast(list[str], payload["aliases"])[0]
    file_set = payload.get("file_set")
    file_name = payload.get("submitted_file_name")

    result = connection.post(
        payload,
        require_aliases=True,
        upload_file=register_config.upload_file,
        upload_duplicate=register_config.upload_duplicate,
        expect_patch=register_config.expect_patch,
        return_original_status_code=True,
    )
    if not isinstance(result, tuple):
        # a dry run, which changes nothing
        return alias, None
    record, status_code = result
    if status_code is None:
        # the existing record needed no changes, or was left alone because upload_duplicate=False
        return alias, None
    # a new record is created by the POST, an existing one is changed by a PUT
    return alias, ChangeLogRow(
        accession=cast(str, record.get("accession", record.get("uuid", alias))),
        file_set_accession="" if file_set is None else _last_path_part(cast(str, file_set)),
        file_name="" if file_name is None else cast(str, file_name),
        new="true" if status_code == requests.codes.created else "false",
    )


def _last_path_part(record_id: str) -> str:
    """Reduce a Portal path such as '/pseudobulk-sets/IGVFDS0000AAAA/' to its accession.

    An accession or alias is returned unchanged.
    """
    return record_id.strip("/").rsplit("/", 1)[-1]


def _iter_changes(
    registered: Iterable[_RegisteredRecord],
    num_records: int,
    update_secs: float,
    logger: logging.Logger,
) -> Iterator[ChangeLogRow]:
    """Yield the changes as payloads are registered, logging progress."""
    t_last = time.time()
    for idx, (record_id, change) in enumerate(registered, start=1):
        logger.debug(f"Processed {record_id}")
        t_now = time.time()
        if t_now - t_last > update_secs:
            t_last = t_now
            logger.info(f"Processed {idx} / {num_records} records.")
        if change is not None:
            yield change


def register(
    *,
    infile: Path,
    profile_id: str,
    dry_run: bool = config_defaults.DRY_RUN,
    igvf_mode: IgvfMode = IgvfMode.prod,
    patch: bool = False,
    overwrite_array_values: bool = config_defaults.OVERWRITE_ARRAY_VALUES,
    continue_on_failed_credentials: bool = config_defaults.CONTINUE_ON_FAILED_CREDENTIALS,
    remove_property: Iterable[str] = config_defaults.REMOVE_PROPERTIES,
    drop_extra_fields: bool = False,
    tries: int = config_defaults.NUM_TRIES,
    delay: float = config_defaults.DELAY,
    backoff: float = config_defaults.BACKOFF,
    upload_file: bool = config_defaults.UPLOAD_FILE,
    upload_duplicate: bool = config_defaults.UPLOAD_DUPLICATE,
    expect_patch: bool = config_defaults.EXPECT_PATCH,
    num_workers: int = 16,
    update_secs: float = 30.0,
    log_level: LogLevel = LogLevel.info,
    log_changes: Path | None = None,
) -> None:
    """Register data with the IGVF Portal.

    Args:
        infile: The JSON, JSONL, or tab-delimited input file.
        profile_id: @id of data to register
        dry_run: if True, don't actually modify the portal or upload data
        igvf_mode: Which IGVF server to use: "prod" or "staging"
        patch: if True, patch data instead of POSTing new data
        overwrite_array_values: If True, when patching data with array values, overwrite old values
          with new valus. If False, extend old data with new values.
        continue_on_failed_credentials: If True, when attempting to re-upload a file, if credentials
          cannot be obtained, skip upload and continue. If False, throw exception. Generally this
          results from a file being finalized, and not needing re-upload.
        expect_patch: If True, then check for an existing record before attempting to post, and
            skip immediately to creating a patch if it does.
        remove_property: Any properties specified here will be removed from the record before
            patching.
        drop_extra_fields: If any non-schema fields are specified in infile, drop them instead of
          raising an exception
        tries: Number of times to try (not retry) uploading each file, in case of failure. Requests
          to the Portal itself are retried separately, by the connection.
        delay: Wait time in seconds before retrying a failed file upload.
        backoff: Multiplicative scale to delay for each successive failed file upload.
        upload_file: If True, actually upload files when posting.
        upload_duplicate: If True, upload file even if a duplicate record exists. Used for uploading
            files when a record POSTed but the upload failed.
        num_workers: Number of connections to the IGVF Portal. Must be >= 1.
        update_secs: Time in seconds between progress logs
        log_level: Log level for output
        log_changes: If set, write a TSV here listing each record that was created or changed, with
          columns accession, file_set_accession, file_name (its submitted_file_name), and new
          ("true" if created, "false" if changed). Only supported when POSTing. A dry run changes
          nothing, so logs no records. If registering fails partway, the records registered
          before the failure are still logged.
    """
    utils.check_access_keys()
    utils.fix_igvf_logging(level=log_level.value)
    logger = utils.get_logger_from_file(__file__, level=log_level.value)
    logger.info(f"Version: {VERSION}")

    register_config = RegisterConfig(
        igvf_mode=igvf_mode,
        profile_id=profile_id,
        dry_run=dry_run,
        num_tries=tries,
        delay=delay,
        backoff=backoff,
        overwrite_array_values=overwrite_array_values,
        remove_properties=[p for prop in remove_property for p in prop.split(",")],
        upload_file=upload_file,
        upload_duplicate=upload_duplicate,
        concurrency=Concurrency.THREAD,
        continue_on_failed_credentials=continue_on_failed_credentials,
        expect_patch=expect_patch,
    )

    if log_changes is not None and (patch or register_config.rm_patch):
        raise ValueError("log_changes is only supported when POSTing, not patching.")

    # Get connection into submit mode:
    connection = register_config.new_connection
    schema: IgvfSchema = connection.profiles.get_profile_from_id(profile_id)

    register_func = (
        _remove_and_patch_payload
        if register_config.rm_patch
        else _patch_payload
        if patch
        else _post_payload
    )

    payloads = list(
        _iter_payloads(schema=schema, infile=infile, drop_extra_fields=drop_extra_fields)
    )

    if num_workers <= 0:
        raise ValueError("num_workers must be positive.")
    with ThreadPoolExecutor(
        max_workers=num_workers,
        initializer=_init_worker,
        initargs=(register_config, connection.profiles),
    ) as executor:
        t_start = time.time()
        changes = _iter_changes(
            executor.map(register_func, payloads, buffersize=2 * num_workers),
            num_records=len(payloads),
            update_secs=update_secs,
            logger=logger,
        )
        if log_changes is None:
            for _ in changes:
                pass
        else:
            utils.write_csv(
                rows=changes, output_csv=log_changes, row_type=ChangeLogRow, sep="\t", logger=logger
            )

    duration = time.time() - t_start
    logger.info(f"Processed {len(payloads)} records in {duration:.1f} sec.")
