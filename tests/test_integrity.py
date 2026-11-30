import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path('tools').resolve()))
import check
import affected
import intake
import reproduce


class Corpus(unittest.TestCase):
    def reject(self, path, mutate, pattern):
        original = check.read(path)
        mutate(original)
        real = check.read
        with patch.object(check, 'read', side_effect=lambda p: original if str(p)==path else real(p)):
            with self.assertRaisesRegex(Exception,pattern):
                check.audit()

    def test_positive(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(len(check.audit()), len(check.read('architecture/interfaces.json')))

    def test_missing_target(self):
        self.reject('architecture/interfaces.json',lambda x:x[0].update(target='C11'),'unresolved endpoint')

    def test_duplicate_interface(self):
        self.reject('architecture/interfaces.json',lambda x:x.append(x[0]),'Duplicate')

    def test_no_automatic_physical_promotion(self):
        self.reject('architecture/interfaces.json',lambda x:x[0]['status'].update(physics='CONDITIONAL'),'decision')

    def test_q10_blocks_no_package(self):
        self.reject('closure/Q10.json',lambda x:x.update(blocks=['A']),'expected')

    def test_q10_covers_residuals(self):
        self.reject('closure/Q10.json',lambda x:x['residuals'].pop(),'residual inventory')

    def test_q10_rejects_altered_input_and_reversed_edge(self):
        q10 = check.read('closure/Q10.json')
        edges = check.indexed(check.read('architecture/interfaces.json'))
        specs = check.indexed([check.read(p) for p in Path('experiments').glob('*/protocol.json')])
        path = 'closure/inputs/q02_frame_transport.json'
        packet = check.read(path)
        packet['invariant']['probe_probability'] = '1'
        read = check.read
        with patch.object(check, 'read', side_effect=lambda p: packet if str(p) == path else read(p)):
            with self.assertRaisesRegex(ValueError, 'differs from producer output'):
                check.validate_received_inputs(q10, edges, specs)
        edges['IF-Q02-Q10-TRANSPORT'].update(source='Q10', target='Q-02')
        with self.assertRaisesRegex(ValueError, 'direction or producer'):
            check.validate_received_inputs(q10, edges, specs)

    def test_unallocated_is_visible(self):
        self.reject('catalog/intake.json',lambda x:x[0].update(unallocated=''),'remainder')

    def test_missing_source_tail(self):
        self.reject('catalog/intake.json',lambda x:x[0]['coverage'].pop(),'missing source tail')

    def test_intake_backlink(self):
        self.reject('catalog/intake.json',lambda x:x[0]['targets'].pop(),'backlink|range targets')

    def test_evidence_must_be_in_snapshot(self):
        self.reject('architecture/interfaces.json',lambda x:x[0]['evidence'][0].update(lines=[1,2]),'uncovered evidence')

    def test_immutable_delete_and_overwrite(self):
        for flag in ('M','D'):
            with self.subTest(flag=flag), patch.object(check,'git',side_effect=[b'a'*40, (flag+'\0results/RUN-x/data\0').encode()]):
                with self.assertRaisesRegex(ValueError,'Append-only'):
                    check.git_changes('a'*40)

    def test_research_manifest_on_failed_and_successful_attempt(self):
        stdout = b'{"assertions":{"test":true}}'
        for code, raw, expected in [(0,stdout,'passed'),(1,b'failed','failed'),(0,b'no diagnostics','failed')]:
            with self.subTest(code=code,raw=raw), tempfile.TemporaryDirectory() as tmp:
                import subprocess
                real_run = subprocess.run
                def launch(args, **kwargs):
                    if len(args)>1 and args[1].endswith('/check.py'):
                        return subprocess.CompletedProcess(args,code,stdout=raw,stderr=b'')
                    return real_run(args,**kwargs)
                with patch.object(reproduce.subprocess,'run',side_effect=launch), contextlib.redirect_stdout(io.StringIO()):
                    reproduce.run_experiment('EXP-charge-orbits','fast',Path(tmp))
                path=next(Path(tmp).glob('RUN-*/manifest.json'))
                self.assertEqual(check.read(path)['status'],expected)
                self.assertEqual((path.parent/'stdout.txt').read_bytes(),raw)
                self.assertTrue((path.parent/'stderr.txt').exists())

    def test_hash_verified(self):
        source=next(Path('provenance').glob('*/source.json'))
        self.reject(str(source),lambda x:x['excerpts'][0].update(sha256='0'*64),'excerpt')

    def test_scope_selects_affected(self):
        spec=check.read('experiments/EXP-charge-orbits/protocol.json')
        self.assertFalse(affected.affected(spec,['questions/Q-09.md']))
        self.assertTrue(affected.affected(spec,['questions/Q-04.md']))
        self.assertTrue(affected.affected(spec,['provenance/SRC-CHARGE/source.json']))

    def test_duplicate_intake_retains_source(self):
        source=check.read('provenance/SRC-CHARGE/source.json')
        with tempfile.TemporaryDirectory() as tmp, patch.object(intake,'download',return_value=b'one\ntwo\n'):
            dest=intake.prepare('SRC-test',source['repository'],source['commit'],source['path'],None,Path(tmp))
            allocation=check.read(dest/'allocation.json')
            self.assertIn(source['id'],allocation['duplicates'])
            self.assertEqual(allocation['state'],'PARTIAL')
            self.assertEqual(check.read(dest/'source.json')['admission'],'SOURCE_ONLY')
            self.assertEqual((dest/'source.txt').read_bytes(),b'one\ntwo\n')


if __name__=='__main__':
    unittest.main()
