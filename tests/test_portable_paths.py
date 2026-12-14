import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


class PortableBundleTests(unittest.TestCase):
    def setUp(self):
        self.samtools = shutil.which('samtools')
        project = Path(__file__).resolve().parents[1]
        self.tool = Path(os.environ.get('TOOL', project / 'build/isamtools')).resolve()
        if self.samtools is None or not self.tool.is_file():
            self.fail('samtools and a built isamtools are required')
        self.fixture = tempfile.TemporaryDirectory(prefix='isam-portable-bundle-test-')
        self.addCleanup(self.fixture.cleanup)
        self.base = base = Path(self.fixture.name)
        self.bundle = bundle = base / 'old_worker_scratch'
        bundle.mkdir()
        self.other = base / 'unrelated_cwd'
        self.other.mkdir()
        self.reference = reference = base / 'reference.fa'
        reference.write_text('>chr1\n' + 'ACGT' * 250 + '\n')
        source = base / 'source.sam'
        source.write_text(
                '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:movie\tSM:synthetic\n'
                'read1\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:movie\tHP:i:1\tPS:i:17\tMM:Z:C+m,0;\tML:B:C,200\tzm:i:5\n'
                'read1\t2048\tchr1\t11\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:movie\tHP:i:2\tPS:i:23\tMM:Z:C+m,0;\tML:B:C,200\tzm:i:5\n'
                'read2\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:movie\tMM:Z:C+m,0;\tML:B:C,201\tzm:i:6\n')
        self.bam = bam = base / 'source.bam'
        self.view = view = bundle / 'hifi.hg38.isam'
        tool = str(self.tool)
        for command in (
            [self.samtools, 'faidx', str(reference)],
            [self.samtools, 'view', '-b', '-o', str(bam), str(source)],
            [self.samtools, 'view', '-C', '-T', str(reference), '-o', 'old_worker_scratch/canon.cram', str(source)],
            [self.samtools, 'index', 'old_worker_scratch/canon.cram'],
            [tool, 'index', '-T', str(reference), 'old_worker_scratch/canon.cram'],
            [tool, 'import', '--strict-tag-policy', '--fast-verify', '--store', 'old_worker_scratch/canon.cram',
             '--store-index', 'old_worker_scratch/canon.ssam', '--aln', str(view), str(bam)],
            [tool, 'sort', '--all', str(view)],
        ):
            self.run_command(command, cwd=base)

    def run_command(self, command, cwd=None):
        result = subprocess.run(command, text=True, capture_output=True, cwd=cwd)
        self.assertEqual(result.returncode, 0, f'{command!r}\n{result.stderr}')
        return result.stdout

    def verify_reconstruction(self, view, extra=(), cwd=None):
        restored = self.base / 'restored.bam'
        self.run_command([str(self.tool), 'view', '-T', str(self.reference), '-1', '-o', str(restored),
                          *extra, str(view)], cwd=cwd)
        self.run_command([self.samtools, 'quickcheck', '-v', str(restored)])
        self.run_command([self.samtools, 'index', str(restored)])
        counts = self.run_command([self.samtools, 'idxstats', str(restored)])
        self.assertEqual(sum(int(fields[2]) + int(fields[3])
                             for line in counts.splitlines() for fields in [line.split('\t')]), 3)

        def records(text):
            return [(tuple(fields[:11]), tuple(sorted(fields[11:])))
                    for line in text.splitlines() for fields in [line.split('\t')]]

        original = self.run_command([self.samtools, 'view', str(self.bam)])
        observed = self.run_command([self.samtools, 'view', str(restored)])
        self.assertEqual(records(observed), records(original))

    def move_bundle(self):
        self.run_command([str(self.tool), 'update', '--store-path', 'canon.cram',
                          '--store-index-path', 'canon.ssam', str(self.view)])
        relocated = self.base / 'restored_archive_bundle'
        self.bundle.rename(relocated)
        self.assertFalse(self.bundle.exists())
        return relocated / 'hifi.hg38.isam'

    def test_cwd_relative_import_paths_are_persisted_without_rebasing(self):
        self.verify_reconstruction(self.view, cwd=self.other)

    def test_relative_archive_paths_after_old_scratch_is_gone(self):
        view = self.move_bundle()
        self.verify_reconstruction(view, cwd=self.other)
        self.verify_reconstruction(Path('restored_archive_bundle/hifi.hg38.isam'), cwd=self.base)

    def test_moved_bundle_finds_store_by_name_next_to_view(self):
        # Import recorded absolute paths into the old folder; nothing was updated.
        relocated = self.base / 'moved_without_update'
        self.bundle.rename(relocated)
        self.verify_reconstruction(relocated / 'hifi.hg38.isam', cwd=self.other)

    def sample_folder_layout(self):
        """results/S/{alignments,store}, store path recorded relative to the
        writer's working directory (as older pipeline versions did)."""
        sample = self.base / 'results' / 'S'
        (sample / 'alignments').mkdir(parents=True)
        shutil.move(str(self.bundle), str(sample / 'store'))
        (sample / 'store' / 'hifi.hg38.isam').rename(sample / 'alignments' / 'all.hg38.isam')
        view = sample / 'alignments' / 'all.hg38.isam'
        self.run_command([str(self.tool), 'update', '--store-path', 'results/S/store/canon.cram',
                          '--store-index-path', 'results/S/store/canon.ssam', str(view)])
        return view

    def test_cwd_relative_store_path_found_from_folders_above_the_view(self):
        view = self.sample_folder_layout()
        self.verify_reconstruction(view, cwd=self.other)
        self.verify_reconstruction(Path('results/S/alignments/all.hg38.isam'), cwd=self.base)

    def test_moved_sample_folder_found_by_store_subfolder(self):
        self.sample_folder_layout()
        restored = self.base / 'restore' / 'S'
        restored.parent.mkdir()
        (self.base / 'results' / 'S').rename(restored)
        self.verify_reconstruction(restored / 'alignments' / 'all.hg38.isam', cwd=self.other)

    def test_found_store_with_other_header_is_refused(self):
        view = self.sample_folder_layout()
        store = self.base / 'results' / 'S' / 'store'
        for name in ('canon.cram', 'canon.cram.crai', 'canon.ssam'):
            (store / name).unlink()
        (self.base / 'other.sam').write_text(
            '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:other\tSM:another\n'
            'read1\t0\tchr1\t1\t60\t8M\t*\t0\t0\tACGTACGT\tIIIIIIII\tRG:Z:other\n')
        for command in (
            [self.samtools, 'view', '-C', '-T', str(self.reference), '-o', 'results/S/store/canon.cram', 'other.sam'],
            [self.samtools, 'index', 'results/S/store/canon.cram'],
            [str(self.tool), 'index', '-T', str(self.reference), 'results/S/store/canon.cram'],
        ):
            self.run_command(command, cwd=self.base)
        result = subprocess.run([str(self.tool), 'view', '-T', str(self.reference), '-o', '/dev/null', str(view)],
                                text=True, capture_output=True, cwd=self.other)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('store_header_hash', result.stderr)

    def test_existing_recorded_store_wins_over_file_next_to_view(self):
        elsewhere = self.base / 'elsewhere'
        elsewhere.mkdir()
        for name in ('canon.cram', 'canon.cram.crai', 'canon.ssam'):
            (self.bundle / name).rename(elsewhere / name)
        self.run_command([str(self.tool), 'update', '--store-path', '../elsewhere/canon.cram',
                          '--store-index-path', '../elsewhere/canon.ssam', str(self.view)])
        (self.bundle / 'canon.cram').write_text('not a store\n')
        (self.bundle / 'canon.ssam').write_text('not an index\n')
        self.verify_reconstruction(self.view, cwd=self.other)

    def update_result(self, *args, stdin=None):
        return subprocess.run([str(self.tool), 'update', *args, str(self.view)],
                              text=True, input=stdin, capture_output=True, cwd=self.base)

    def test_set_file_stores_exact_file_contents(self):
        value = 'line one\nline two\tTAB\n\n'
        (self.base / 'value.txt').write_text(value)
        result = self.update_result('--set-file', 'note_from_file=value.txt')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(('note_from_file' + value).encode(), self.view.read_bytes())
        result = self.update_result('--set-file', 'note_from_stdin=-', stdin='piped\n')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(b'note_from_stdinpiped\n', self.view.read_bytes())

    def test_set_file_store_path_links_the_store(self):
        (self.base / 'store-path.txt').write_text('canon.cram')
        (self.base / 'store-index-path.txt').write_text('canon.ssam')
        result = self.update_result('--set-file', 'store_path=store-path.txt',
                                    '--set-file', 'store_index_path=store-index-path.txt')
        self.assertEqual(result.returncode, 0, result.stderr)
        relocated = self.base / 'restored_archive_bundle'
        self.bundle.rename(relocated)
        self.verify_reconstruction(relocated / 'hifi.hg38.isam', cwd=self.other)

    def test_set_file_rejects_bad_input_and_changes_nothing(self):
        before = self.view.read_bytes()
        (self.base / 'nul.bin').write_bytes(b'a\0b')
        for args, message in ((('--set-file', 'k=nul.bin'), 'NUL byte'),
                              (('--set-file', 'k=absent.txt'), 'cannot open'),
                              (('--set-file', 'no-equals'), 'KEY=FILE'),
                              (('--set-file', '=value.txt'), 'KEY=FILE'),
                              (('--set', 'k=v', '--set-file', 'k2=absent.txt'), 'cannot open')):
            result = self.update_result(*args)
            self.assertNotEqual(result.returncode, 0, args)
            self.assertIn(message, result.stderr)
        self.assertEqual(self.view.read_bytes(), before)

    def test_explicit_relative_overrides_still_use_caller_cwd(self):
        view = self.move_bundle()
        self.run_command([str(self.tool), 'update', '--store-path', 'absent.cram',
                          '--store-index-path', 'absent.ssam', str(view)])
        self.verify_reconstruction(view, extra=('--store', 'restored_archive_bundle/canon.cram',
                                               '--store-index', 'restored_archive_bundle/canon.ssam'), cwd=self.base)

    def test_query_resolves_relative_store_path_from_relocated_ssam(self):
        self.run_command([str(self.tool), 'update', '--set', 'store_path=canon.cram',
                          str(self.bundle / 'canon.ssam')])
        view = self.move_bundle()
        names = self.base / 'qnames.txt'
        names.write_text('read1\nread2\n')
        observed = self.run_command([str(self.tool), 'query', '--source',
                                    'canon:' + str(view.parent / 'canon.ssam'),
                                    '--qnames', str(names), '--columns',
                                    'qname,canon.region', '--no-header'], cwd=self.other)
        self.assertEqual(observed.splitlines(), ['read1\tchr1:1-8', 'read2\t.'])

    def test_rehint_uses_bundle_paths_and_persists_cwd_relative_overrides(self):
        view = self.move_bundle()
        self.run_command([str(self.tool), 'rehint', str(view)], cwd=self.other)
        self.verify_reconstruction(view, cwd=self.other)
        twice = self.base / 'twice_restored_bundle'
        view.parent.rename(twice)
        view = twice / 'hifi.hg38.isam'
        self.verify_reconstruction(view, cwd=self.other)
        self.run_command([str(self.tool), 'rehint', '--store', 'twice_restored_bundle/canon.cram',
                          '--store-index', 'twice_restored_bundle/canon.ssam', str(view)], cwd=self.base)
        self.verify_reconstruction(view, cwd=self.other)


if __name__ == '__main__':
    unittest.main()
