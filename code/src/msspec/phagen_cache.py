"""Strict manifest-based reuse of completed PHAGEN outputs."""

import hashlib
import json
import os
import re
import tempfile


CACHE_FORMAT = 1
REQUIRED_PHAGEN_OUTPUTS = (
    "tmatrix.tl",
    "tmatrix.rad",
    "cluster.clu",
    os.path.join("div", "molinpot3.out"),
)


def normalized_input_digest(filename):
    """Hash PHAGEN input while ignoring its auto-generated comment lines."""
    with open(filename, "r") as stream:
        content = stream.read()
    content = re.sub(r" c .*\n", "", content)
    return hashlib.sha256(content.encode("utf-8")).hexdigest()


def _sha256_file(filename):
    digest = hashlib.sha256()
    with open(filename, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_phagen_cache_manifest(input_filename, output_folder, producer_filename=None):
    """Record a fresh run; identify its library when supplied by the caller."""
    manifest = _phagen_cache_manifest(input_filename, output_folder, "fresh_phagen_run")
    if producer_filename is not None:
        manifest["producer"] = {
            "library_path": os.path.realpath(producer_filename),
            "library_sha256": _sha256_file(producer_filename),
        }
    return _write_phagen_cache_manifest(output_folder, manifest)


def import_legacy_phagen_cache_manifest(input_filename, output_folder):
    """Record current hashes while explicitly marking legacy provenance unknown."""
    manifest = _phagen_cache_manifest(
        input_filename, output_folder, "legacy_import_unverified"
    )
    return _write_phagen_cache_manifest(output_folder, manifest)


def write_derived_phagen_cache_manifest(input_filename, output_folder,
                                      source_manifest, derivation):
    """Record filtered outputs without promoting their validated source origin."""
    manifest = dict(source_manifest)
    manifest.update(_phagen_cache_manifest(
        input_filename, output_folder, source_manifest["provenance"]
    ))
    manifest["source_outputs"] = source_manifest.get(
        "source_outputs", source_manifest["outputs"]
    )
    manifest["derivation"] = derivation
    return _write_phagen_cache_manifest(output_folder, manifest)


def _write_phagen_cache_manifest(output_folder, manifest):
    manifest_filename = os.path.join(output_folder, "phagen_cache.json")
    fd, temporary_filename = tempfile.mkstemp(
        prefix=".phagen_cache.", suffix=".tmp", dir=output_folder
    )
    try:
        with os.fdopen(fd, "w") as stream:
            json.dump(manifest, stream, indent=2, sort_keys=True)
            stream.write("\n")
        os.replace(temporary_filename, manifest_filename)
    except Exception:
        try:
            os.unlink(temporary_filename)
        except OSError:
            pass
        raise
    return manifest_filename


def _phagen_cache_manifest(input_filename, output_folder, provenance):
    outputs = {}
    for relative_path in REQUIRED_PHAGEN_OUTPUTS:
        filename = os.path.join(output_folder, relative_path)
        if not os.path.isfile(filename) or os.path.getsize(filename) == 0:
            raise RuntimeError(
                "Cannot record PHAGEN cache: required output is missing or "
                "empty: {}".format(filename)
            )
        outputs[relative_path] = _sha256_file(filename)

    manifest = {
        "format": CACHE_FORMAT,
        "provenance": provenance,
        "input_sha256": normalized_input_digest(input_filename),
        "outputs": outputs,
    }
    return manifest


def validate_phagen_cache(input_filename, expected_input_digest, output_folder):
    """Fail closed unless input, manifest, and all required outputs agree."""
    manifest_filename = os.path.join(output_folder, "phagen_cache.json")
    if not os.path.isfile(input_filename):
        raise RuntimeError("PHAGEN cache input is missing: {}".format(input_filename))
    cached_input_digest = normalized_input_digest(input_filename)
    if cached_input_digest != expected_input_digest:
        raise RuntimeError(
            "PHAGEN cache input does not match the current material and "
            "parameters; refusing to run PHAGEN in reuse mode"
        )
    if not os.path.isfile(manifest_filename):
        raise RuntimeError(
            "PHAGEN cache manifest is missing: {}. Run PHAGEN once normally "
            "to create a verified cache.".format(manifest_filename)
        )

    try:
        with open(manifest_filename, "r") as stream:
            manifest = json.load(stream)
    except (OSError, ValueError) as error:
        raise RuntimeError("Cannot read PHAGEN cache manifest: {}".format(error))

    if manifest.get("format") != CACHE_FORMAT:
        raise RuntimeError("Unsupported PHAGEN cache manifest format")
    # Old manifests identify no producer; reuse must not invent a fresh origin.
    provenance = manifest.setdefault("provenance", "legacy_import_unverified")
    if provenance not in (
        "fresh_phagen_run", "legacy_import_unverified"
    ):
        raise RuntimeError("PHAGEN cache manifest has invalid provenance")
    manifest_input_digest = manifest.get("input_sha256")
    if manifest_input_digest != cached_input_digest:
        raise RuntimeError("PHAGEN cache input hash does not match its manifest")

    producer = manifest.get("producer")
    if producer:
        # The binary built the t-matrix; if it changed, the cache is stale.
        library_path = producer.get("library_path")
        library_sha256 = producer.get("library_sha256")
        if not library_path or not library_sha256:
            raise RuntimeError("PHAGEN cache manifest has an invalid producer record")
        if not os.path.isfile(library_path):
            raise RuntimeError(
                "PHAGEN producer library is missing: {}".format(library_path)
            )
        if _sha256_file(library_path) != library_sha256:
            raise RuntimeError(
                "PHAGEN producer library changed since the cache was written"
            )

    outputs = manifest.get("outputs")
    if not isinstance(outputs, dict):
        raise RuntimeError("PHAGEN cache manifest has no valid output hashes")
    for relative_path in REQUIRED_PHAGEN_OUTPUTS:
        filename = os.path.join(output_folder, relative_path)
        expected_hash = outputs.get(relative_path)
        if not os.path.isfile(filename) or os.path.getsize(filename) == 0:
            raise RuntimeError(
                "PHAGEN cache output is missing or empty: {}".format(filename)
            )
        if not expected_hash or _sha256_file(filename) != expected_hash:
            raise RuntimeError(
                "PHAGEN cache output failed manifest verification: {}".format(
                    filename
                )
            )
    return manifest
