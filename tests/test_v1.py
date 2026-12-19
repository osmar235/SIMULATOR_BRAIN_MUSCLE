"""Scientific regression tests on synthetic records only, no model fitting."""
import hashlib,json,unittest,tempfile
from importlib.resources import files
from pathlib import Path
import numpy as np
import brain_emg as sim


class RecordingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rec=sim.record(duration_s=8)

    def test_version(self):
        from importlib.metadata import version
        self.assertEqual(version('brain-emg-research'),sim.__version__)
        self.assertEqual(sim.__version__,'1.0.0')

    def test_reference_spike_hashes(self):
        data=files('brain_emg').joinpath('data/reference_65.json')
        for name,row in json.loads(data.read_text()).items():
            out=sim.simulate(profile=name,seed=65,duration_s=30)
            self.assertEqual(hashlib.sha256(out['spikes']).hexdigest(),row['spikes_sha256'])

    def test_shapes_and_clock(self):
        x=self.rec
        self.assertEqual(x['time_s'].shape,(4000,))
        self.assertEqual(x['A_spikes_5k'].shape,(72,40000))
        self.assertEqual(sim.raster(x).shape,(72,45000))
        self.assertFalse(np.array_equal(x['A_spikes_5k'],x['B_spikes_5k']))
        self.assertTrue(np.array_equal(x['A_command_5k'],x['B_command_5k']))
        self.assertTrue(np.array_equal(abs(x['A_interference_1k']),x['A_rectified_1k']))
        self.assertEqual(sim.unit_statistics(sim.raster(x))['cst_1k'].shape,(8000,))

    def test_operations(self):
        for rep in ('interference','rectified'):
            x,y=sim.pair(self.rec,'EEG_EMG',rep)
            b,a=sim.pair(self.rec,'EMG_EMG',rep)
            self.assertIs(x,self.rec['eeg_500'])
            self.assertIs(b,self.rec['B_'+rep+'_500'])
            self.assertIs(y,a)
        with self.assertRaises(ValueError):
            sim.pair(self.rec,'EMG_EMG','mixed')

    def test_polarity(self):
        p=sim.contributions(sim.raster(self.rec))
        np.testing.assert_allclose(p['interference'],self.rec['A_interference_1k'],atol=1e-12)
        self.assertTrue((p['rectified']<=p['sum_rectified']+1e-12).all())
        self.assertTrue(0<=p['cancellation']<=1)

    def test_serialization_and_overwrite(self):
        with tempfile.TemporaryDirectory() as temp:
            f=Path(temp)/'test.npz'
            sim.save_recording(f,self.rec)
            z=sim.load_recording(f)
            self.assertEqual(z['metadata'],self.rec['metadata'])
            np.testing.assert_array_equal(z['eeg_500'],self.rec['eeg_500'])
            with self.assertRaises(FileExistsError):
                sim.save_recording(f,self.rec)

    def test_gain_and_timing(self):
        t=np.arange(3000)/500
        a=np.sin(2*np.pi*20*t)
        b=np.cos(2*np.pi*10*t)
        np.testing.assert_allclose(sim.change_band(a+b,500,'beta',.95),.95*a+b,atol=1e-12)
        z=sim.change_band(a+b,500,'beta',.95,(2,1))
        np.testing.assert_array_equal(z[:1000],(a+b)[:1000])
        np.testing.assert_array_equal(z[1500:],(a+b)[1500:])
        with self.assertRaises(ValueError):
            sim.change_band(a,500,'beta',.95,(5,2))

    def test_calibration_scope(self):
        d=sim.compare(self.rec,'EMG_EMG','interference',seconds=4.5,start=1)
        self.assertNotIn('area',d)
        self.assertTrue(all(0<=v<=1 for v in d.values()))
        with self.assertRaises(ValueError):
            sim.compare(self.rec,'EEG_EMG','rectified',seconds=4.5,start=1,calibration='required')
        with self.assertRaises(ValueError):
            sim.compare(self.rec,'EEG_EMG','interference',seconds=108)

    def test_raw_fourier(self):
        x=self.rec['eeg_500']
        self.assertAlmostEqual(sim.fourier(x,x),1.)
        with self.assertRaises(ValueError):
            sim.fourier(x,np.zeros_like(x))
        a=sim.processing(self.rec,'EEG_EMG','rectified',seconds=6,start=1)
        self.assertEqual(len(a),4)
        self.assertTrue(all(np.isfinite(list(a.values()))))

    def test_task_and_independence(self):
        x=sim.trial(index=0)
        y=sim.trial(index=1)
        r=sim.task_scores([x,y])
        self.assertEqual(r['trials'],2)
        self.assertEqual(len(r['difference']),5)
        self.assertTrue(0<=r['event']['area_fraction']<=1)
        with self.assertRaises(ValueError):
            sim.task_scores([x,x])
        with self.assertRaises(ValueError):
            sim.task_scores([])

    def test_inputs(self):
        for kw in ({'seed':-1},{'band':'omega'},{'duration_s':1},{'muscles':3},
                   {'motor_stream':52007},{'gain':-1},{'configuration_name':'MVC'}):
            with self.assertRaises(ValueError):
                sim.record(duration_s=2,**kw) if 'duration_s' not in kw else sim.record(**kw)

    def test_archive(self):
        t=sim.article_rows('direction',scope='band',stim='beta',seconds=108.0,method='Fourier',
                           loss_pct=5,subset='all30',noise='other')
        self.assertEqual([int(x['down']) for x in t if x['pair'] in ('EEG_EMG','EMG_EMG')],[13,14,25,15])
        self.assertEqual(len(sim.article_rows('archived_tests')),1152)
        self.assertEqual(len(sim.ROOTS),30)

    def test_signal_replacement(self):
        x=sim.record(duration_s=8,muscles=1,background_stream=64001)
        self.assertFalse(np.array_equal(x['eeg_500'],self.rec['eeg_500']))
        np.testing.assert_array_equal(x['A_spikes_5k'],self.rec['A_spikes_5k'])
        with self.assertRaises(ValueError):
            sim.pair(x,'EMG_EMG','rectified')

    def test_grid(self):
        from brain_emg.locator import pick
        self.assertEqual(sim.anatomy(0)[0].shape,(72,12,4))
        with self.assertRaises(ValueError):
            pick(np.zeros((12,2048)),4)
        self.assertFalse(pick(np.zeros((13,2048)),4)['eligible'])
        with self.assertRaises(ValueError):
            sim.electrode_bank(spacing_mm=2)

    def test_tone(self):
        x=sim.record(duration_s=4,tone_hz=40,second_gain=.9,delays_ms=(6,9))
        self.assertEqual(np.argmax(abs(np.fft.rfft(x['A_command_5k']))),160)
        self.assertAlmostEqual(np.std(x['B_command_5k'])/np.std(x['A_command_5k']),.9)

