"""Engineering contracts only. No scientific model/analysis is executed."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib,json,unittest
from unittest.mock import patch
from brain_emg import configuration,list_configurations,preset,simulate_configuration
from brain_emg.evidence import evidence_index,evidence_bytes,export_evidence,archived_summary
from brain_emg.verification import verify_installation


class InstallationContracts(unittest.TestCase):
    def test_installed_file_integrity(self):
        self.assertEqual(verify_installation()['status'],'PASS')

    def test_operating_points_preserve_profile_and_are_fresh(self):
        names=list_configurations()
        self.assertEqual(len(names),4)
        self.assertIsNone(configuration('native_c216')['external_tonic'])
        self.assertEqual(configuration('benchmark_c216')['external_tonic'],4.099447202166065)
        self.assertEqual(preset('c216_research')['tonic'],2.4)
        a=configuration('native_c216');a['tonic']=0
        self.assertEqual(configuration('native_c216')['tonic'],2.4)
        p=preset('c216_research');p['thresholds'][0]=0
        self.assertEqual(preset('c216_research')['thresholds'][0],-.055)

    def test_adapter_delegates_without_running_forward_model(self):
        sentinel=object()
        with patch('brain_emg.simulation.simulate',return_value={'spikes':sentinel}) as call:
            result=simulate_configuration('benchmark_baseline',seed=65,duration_s=30,condition='both')
            self.assertIs(result['spikes'],sentinel)
            call.assert_called_once_with(profile='baseline_v0571',seed=65,duration_s=30,condition='both',external_tonic=3.9272683629380705)

    def test_explicit_configuration_and_evidence_allowlist(self):
        with self.assertRaises(ValueError):configuration('30pctMVC')
        with self.assertRaises(ValueError):evidence_bytes('../configurations.json')

    def test_all_saved_evidence_hashes(self):
        for name,row in evidence_index()['files'].items():
            self.assertEqual(hashlib.sha256(evidence_bytes(name)).hexdigest(),row['sha256'])
        # Checking an existing JSON field, not reconstructing the test family.
        self.assertEqual(archived_summary()['tests'],240)

    def test_export_refuses_overwrite(self):
        with TemporaryDirectory() as folder:
            dest=Path(folder)/'saved'
            count=export_evidence(dest)
            self.assertEqual(count,len(evidence_index()['files']))
            with self.assertRaises(FileExistsError):export_evidence(dest)
            self.assertTrue((dest/'EVIDENCE_INDEX.json').is_file())

    def test_mit_metadata_and_retained_installed_notices(self):
        from importlib import metadata
        report=verify_installation()
        self.assertEqual(report['license'],'MIT')
        info=metadata.metadata('brain-emg-research')
        self.assertIn('MIT License',info['License'])
        self.assertIn('License :: OSI Approved :: MIT License',info.get_all('Classifier'))

    def test_primitives_import_without_forward_execution(self):
        from brain_emg import physical,observer,matched
        self.assertEqual(physical.FiniteFiberConfig().fs_hz,5000.)
        self.assertEqual(observer.PARAMS['C_s_F'],200e-12)
        self.assertTrue(callable(matched.matched_band_coherence))

if __name__=='__main__':unittest.main()
