"""Release assets include portable runtime evidence while excluding raw inputs and install markers."""
import hashlib
import json
from pathlib import Path
import tarfile

import pytest

from scripts.build_data_release import build


def test_portable_expression_and_audit_data_are_checksum_pinned(tmp_path):
    source = tmp_path / 'source'
    files = {'data_components.json': b'{"schema_version":1}',
             'sparse_datasets/catalogue.json': b'{"datasets":[]}',
             'sparse_datasets/source-descriptor.json': b'{"numeric_payload_verified":true}',
             'nodes.parquet': b'core nodes', 'rnaseq/snapshot.json': b'{}',
             'published_expression/source_pack/ToxoDB_release38.parquet': b'source measurements',
             'published_expression/source_pack/prepare_published_rsem.py': b'# original adapter source',
             'processing_audit/dataset_coverage.tsv': b'original coverage',
             'processing_audit/all_geo_samples/GSE1/geo-samples.json': b'{}',
             'processing_audit/rna_technical_qc/report.csv': b'sample,missing\noriginal,0\n',
             'source_matrices/source_pack/values.parquet': b'original submitted values',
             'source_matrices/source_pack/manifest.json': b'{}',
             'deposited_values/source_pack/values.parquet': b'original other measurements',
             'deposited_values/source_pack/source_tokens.parquet': b'literal source tokens',
             'platform_identifiers/GPL1-source/links.parquet': b'original identifier associations',
             'platform_identifiers/GPL1-source/independent_validation.json': b'{}'}
    for name, body in files.items():
        path=source/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(body)
    for name in ['data_release.json','processing_audit/source.body','processing_audit/download.part',
                 'sparse_coordinates/source/entries.parquet','sparse_axes/source/axis.parquet']:
        path=source/name;path.parent.mkdir(parents=True,exist_ok=True);path.write_text('must not enter the release')
    descriptor = tmp_path / 'descriptor.json'
    info = build(source,tmp_path/'output',descriptor)
    # rna_technical_qc is read by no module, and all_geo_samples only through the store, so each
    # ships as one pack with its exact bytes (instruction 102).
    # Source matrices and platform identifier links ship one pack per sub-folder, read the same way.
    packed = {'processing_audit/rna_technical_qc/report.csv', 'processing_audit/all_geo_samples/GSE1/geo-samples.json',
              'source_matrices/source_pack/values.parquet', 'source_matrices/source_pack/manifest.json',
              'platform_identifiers/GPL1-source/links.parquet',
              'platform_identifiers/GPL1-source/independent_validation.json',
              'sparse_datasets/catalogue.json', 'sparse_datasets/source-descriptor.json'}
    loose = {k: v for k, v in files.items() if k not in packed}
    pack_name = 'processing_audit/rna_technical_qc.pack.parquet'
    packs = {pack_name, 'processing_audit/all_geo_samples.pack.parquet',
             'source_matrices/source_pack.pack.parquet', 'platform_identifiers/GPL1-source.pack.parquet',
             'sparse_datasets.pack.parquet'}
    assert set(info['files'])==set(loose)|packs
    asset=tmp_path/'output'/info['asset']
    assert hashlib.sha256(asset.read_bytes()).hexdigest()==info['sha256']
    assert json.loads(descriptor.read_text())==info
    with tarfile.open(asset) as archive:
        assert set(archive.getnames())==set(loose)|packs
        for name,body in loose.items():
            assert archive.extractfile(name).read()==body
            assert info['files'][name]['sha256']==hashlib.sha256(body).hexdigest()
        pack = tmp_path / 'rna.pack.parquet'
        pack.write_bytes(archive.extractfile(pack_name).read())
        matrices = tmp_path / 'matrices.pack.parquet'
        matrices.write_bytes(archive.extractfile('source_matrices/source_pack.pack.parquet').read())
    from parascape import store
    assert store.file_bytes(pack, 'report.csv') == files['processing_audit/rna_technical_qc/report.csv']
    assert store.file_bytes(matrices, 'values.parquet') == files['source_matrices/source_pack/values.parquet']


def test_release_builder_rejects_a_linked_runtime_data_directory(tmp_path):
    source=tmp_path/'source';source.mkdir();(source/'nodes.parquet').write_bytes(b'core')
    elsewhere=tmp_path/'elsewhere';elsewhere.mkdir();(elsewhere/'measurement.json').write_text('{}')
    (source/'published_expression').symlink_to(elsewhere,target_is_directory=True)
    with pytest.raises(ValueError,match='symlinks'):
        build(source,tmp_path/'output',tmp_path/'descriptor.json')
