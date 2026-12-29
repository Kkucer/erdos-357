"""Replay D's potential and test all equality paths after only one incoming edge."""
import collections
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

here = pathlib.Path(__file__).resolve().parent
tmp = '/private/var/folders/75/qtwnvmwn0mx0w7zckmr96rvh0000gn/T/opencode'


def early_edges():
    # Compile a transient variant. Retain all potential and fixed point checks.
    source = (here/'D/scan.cpp').read_text()
    assert source.count('if(dump)for') == 1
    source = source.replace('if(dump)for','if(t==1)for')
    source = source.replace('    generate(live);', '''    generate(live);
    FILE* out = fopen("pot.bin", "wb");
    assert(out);
    for (int i=0; i<N; ++i) fputc(live[i]?pot[i]:255, out);
    assert(!fclose(out));''')
    with tempfile.TemporaryDirectory(dir=tmp) as where:
        exe = where+'/early'
        subprocess.run(['clang++','-Wall','-Wextra','-O3','-std=c++17','-x','c++','-','-o',exe],
                       input=source, text=True, check=True)
        lines = subprocess.check_output([exe],text=True,cwd=where).splitlines()
        potential = (pathlib.Path(where)/'pot.bin').read_bytes()
        assert len(potential) == 2**21 and potential.count(255) == 2**21 - 635697
        print('potential SHA256', hashlib.sha256(potential).hexdigest())
        if '--save' in sys.argv:
            target = here/'potential.bin'
            if target.exists():
                assert target.read_bytes() == potential
            else:
                with target.open('xb') as output:
                    output.write(potential)
    graph = collections.defaultdict(list)
    for line in lines:
        if '->' not in line:
            print(line)
            continue
        left, right = (tuple(map(int, part.split())) for part in line.split('->'))
        assert right not in graph[left]
        graph[left].append(right)
    assert sum(map(len,graph.values())) == 7146
    return graph, potential


def admissible(path):
    # Positions are integer offsets from d*t. Check only pairs with equal
    # coefficient of t; prefix differences enumerate all consecutive runs.
    seen = set()
    for i,(stride,offset,width) in enumerate(((3,0,9),(4,3,6),(6,7,6))):
        word = path[0][i]
        for j,state in enumerate(path[1:],1):
            shift = j*stride
            assert (word >> shift) == state[i] % (1 << (width-stride))
            word |= state[i] << shift
        seq = (offset+k for k in range(word.bit_length()) if word & (1<<k))
        sums = [0, *itertools.accumulate(seq)]
        this = {(stride*(b-a), sums[b]-sums[a]) for a,b in itertools.combinations(range(len(sums)),2)}
        if seen & this:
            return False
        seen |= this
    return True


def incoming(paths, potential):
    def pot(state):
        a,b,c = state
        return potential[4096*a+64*b+c]
    survivors = []
    for p in paths:
        a,b,c = p[0]
        reward = 4*bin(a>>6).count('1')+8*bin(b>>2).count('1')+4*bin(c).count('1')
        required = reward + pot(p[0]) - 51
        if required < 0:
            continue
        for i,j,k in itertools.product(range(8), range(16), range(64)):
            prev = ((a*8+i)%512, (b*16+j)%64, k)
            full = (prev,)+p
            if pot(prev) == required and admissible(full):
                survivors.append(full)
    return survivors


def link(paths, potential):
    # A single unit loss between two long exact runs. Overlap bits determine
    # compatibility. The combinatorial check uses the entire resulting word.
    by_start = collections.defaultdict(list)
    for p in paths:
        a,b,c = p[0]
        by_start[a%64,b%4].append(p)
    def pot(s):
        a,b,c = s
        return potential[4096*a+64*b+c]
    compatible = unit = passes = 0
    for p in paths:
        a,b,c = p[-1]
        for r in by_start[a>>3,b>>4]:
            compatible += 1
            x,y,z = r[0]
            reward = 4*bin(x>>6).count('1')+8*bin(y>>2).count('1')+4*bin(z).count('1')
            if 51 + pot(p[-1]) - reward - pot(r[0]) == 1:
                unit += 1
                if admissible(p+r):
                    passes += 1
    print('overlap, unit, full', compatible, unit, passes)
    if (compatible, unit, passes) != (16006, 0, 0):
        raise AssertionError('unexpected compatibility counts for the eleven-step proof')
    if passes == 0:
        print('double block', 2*len(paths[0])-1, 'coefficient',
              Fraction(11,36)+(51-Fraction(2,2*len(paths[0])-1))/288)


def search(graph, potential):
    paths = [(x,) for x in graph]
    for k, expected in enumerate((7146, 5601, 1316, 70, 0), 1):
        following = [p+(y,) for p in paths for y in graph.get(p[-1],()) if admissible(p+(y,))]
        print('suffix', k, 'survivors', len(following))
        if len(following) != expected:
            raise AssertionError(f'suffix {k}: expected {expected} paths')
        if not following:
            print('last witness', paths[0])
            loss = Fraction(1,k+1)
            print('block', k+1, 'coefficient', Fraction(11,36)+(51-loss)/288)
            full = incoming(paths, potential)
            print('full paths length', k, 'survivors', len(full))
            if len(full) != 1266:
                raise AssertionError('unexpected count of five-step paths')
            print('witness', full[0])
            link(full, potential)
            print('U203_PATHS_OK')
            return
        paths = following
    raise AssertionError('a five-step suffix survived')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run with assertions enabled')
    search(*early_edges())
