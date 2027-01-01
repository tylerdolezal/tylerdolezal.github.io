import os, tempfile, subprocess, unittest
from pathlib import Path
SCRIPT=Path(__file__).resolve().parents[1]/'src/templates/native-mpi-runtime.sh'
class NativeMPIReceiptTests(unittest.TestCase):
    def test_consistent_mpi_and_reject_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);b=p/'bin';b.mkdir();lib=p/'lib';lib.mkdir();other=p/'other';other.mkdir()
            for x in (lib/'libmpi.so.40',lib/'liblammps.so.0',other/'libmpi.so.40'):x.write_text(str(x))
            (b/'mpirun').write_text('#!/bin/sh\necho "mpirun (Open MPI) 4.1.4"\n')
            (b/'ompi_info').write_text(f'#!/bin/sh\necho "path:libdir:{lib}"\n')
            (b/'ldd').write_text(f'''#!/bin/sh
case "$TEST_MODE" in
missing) echo 'libtorch.so => not found';;
mismatch) echo 'libmpi.so.40 => {other}/libmpi.so.40 (0x0)';;
*) echo 'libmpi.so.40 => {lib}/libmpi.so.40 (0x1)';;
esac
''')
            for f in b.iterdir():f.chmod(0o755)
            env={**os.environ,'PATH':str(b)+':'+os.environ['PATH'],'MACE_MPI_LAUNCHER':str(b/'mpirun'),
                 'MACE_EXPECTED_LIBRARY':str(lib/'liblammps.so.0'),'MACE_EXPECTED_PYROOT':str(p),'MACE_LAMMPS_SOURCE_COMMIT':'pin','LD_LIBRARY_PATH':''}
            def run(phase,mode='good'):
                return subprocess.run(['bash','-c',f'source "{SCRIPT}"; sf_native_mpi_runtime {phase} "{p}/empty"'],env={**env,'TEST_MODE':mode},cwd=p,capture_output=True,text=True)
            self.assertNotEqual(run('production').returncode,0)
            self.assertEqual(run('prepare').returncode,0)
            self.assertEqual(run('production').returncode,0)
            for mode in ('missing','mismatch'):self.assertNotEqual(run('production',mode).returncode,0)
            (lib/'liblammps.so.0').write_text('changed')
            self.assertNotEqual(run('production').returncode,0)
if __name__=='__main__':unittest.main()
