"""Run from repository root. Checks snapshots, historical prefix, Lean declarations, and finite tests."""
import hashlib
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
EXP = HERE.parent.parent


def snapshots():
    table = (HERE / 'INDEX.md').read_text()
    for name in ['STATUS.md', 'shift_energy.md', 'ShiftEnergy.lean', 'shift_energy_check.py']:
        old = (HERE/'baseline'/name).read_bytes()
        digest = hashlib.sha256(old).hexdigest()
        assert f'|{name}|{len(old)}|`{digest}`|' in table
        now = (EXP/name).read_bytes()
        if name == 'STATUS.md':
            # New handoff can precede old progress; retain every old byte in order.
            header, sep, body = old.partition(b'## ')
            assert sep and now.startswith(header) and now.endswith(sep + body)
        elif name == 'shift_energy.md':
            assert now.startswith(old)
        else:
            assert old == now
        print('baseline', name, digest, 'OK')


def lean(path):
    src = path.read_text()
    thms = re.findall(r'^theorem (\w+)', src, re.M)
    requests = re.findall(r'^#print axioms (\w+)', src, re.M)
    assert thms and sorted(thms) == sorted(requests), (thms, requests)
    result = subprocess.run(['lake', 'env', 'lean', str(path.relative_to(Path.cwd()))],
                            capture_output=True, text=True)
    out = result.stdout + result.stderr
    if result.returncode or 'warning:' in out:
        raise RuntimeError(out)
    rows = re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", out)
    assert sorted(t.rsplit('.', 1)[-1] for t, _ in rows) == sorted(thms), out
    axioms = {a.strip() for _, items in rows for a in items.split(',')}
    assert axioms <= {'propext', 'Classical.choice', 'Quot.sound'}, axioms
    print(path.name, 'exit', result.returncode, 'theorems', len(thms), 'requests',
          len(requests), 'reports', len(rows), 'axioms', sorted(axioms))


def python(path):
    result = subprocess.run([sys.executable, '-B', '-W', 'error', str(path)],
                            capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    lines = result.stdout.splitlines()
    print(path.relative_to(EXP), 'exit', result.returncode, 'lines', len(lines))
    print('\n'.join(lines if len(lines) <= 6 else lines[:2]+lines[-3:]))


if __name__ == '__main__':
    snapshots()
    if '--snapshot' not in sys.argv:
        print(subprocess.check_output(['lake', 'env', 'lean', '--version'], text=True).strip())
        for file in [EXP/'ShiftEnergy.lean', HERE/'ArcCharge.lean', HERE/'E/Audit198E.lean']:
            lean(file)
        for file in [EXP/'shift_energy_check.py', HERE/'modulation_check.py',
                     *sorted(HERE.glob('[ABCDE]/*.py'))]:
            python(file)
