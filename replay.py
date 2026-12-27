"""Recompute both improvements and the quadratic interpolation test offline."""
import argparse
from array import array
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import filecmp
import json
import os
import subprocess
import sys
import tempfile
ROOT=Path(__file__).resolve().parent
V=ROOT/'verify'
sys.path.insert(0,str(V))
from verify import verify, require
SIDON=Fraction(119382764004417097653578888478137911740040488,79448668454054743311215228537992585820439889)
OVERLAP=Fraction(211593716563708023789478804323635925,555575763863226556252763107226550272)
def read(path):
    x=array('Q')
    x.frombytes(path.read_bytes())
    if sys.byteorder!='little': x.byteswap()
    return x

def audit(args):
    subprocess.run(['sh','build.sh'],cwd=V,check=True)
    subprocess.run([sys.executable,'-IB','test.py'],cwd=V,check=True)
    if args.gmp:
        cxx=os.environ.get("CXX","clang++" if sys.platform=="darwin" else "g++")
        libs=['-l:libgmp.so.10'] if sys.platform.startswith('linux') else ['-L/opt/homebrew/lib','-lgmp']
        subprocess.run([cxx,"-std=c++17","-O3","square.cpp",*libs,"-o","square"],cwd=V,check=True)
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        for mode,baseline,parent,reference,n in [('sidon',SIDON,'NR.bin','NR',989586),('overlap',OVERLAP,'parent.u64','parent',1753088)]:
            directory=ROOT/mode
            names=[(parent,reference),('candidate.u64',mode)]
            results=[]
            profiles=[]
            for name,tag in names:
                path=directory/name
                expected=json.loads((ROOT/'reports'/(tag+'.json')).read_text())
                coeff=work/'ntt.bin'
                res=verify(mode,path,coeff,expected=expected['exact'],expected_hash=expected['input_sha256'],
                           better_than=baseline if name!=parent else None,expect_n=n)
                for key in ['peak','sum','index_or_shift','ties','coeff_sha256','runner_up','gap']:
                    require(res[key]==expected[key], 'changed '+key)
                if args.gmp:
                    alt=work/'gmp.bin'
                    subprocess.run([str(V/'square'),str(path),str(alt),str(res['denominator'] or 0)],check=True)
                    require(filecmp.cmp(coeff,alt,shallow=False),'full profile mismatch')
                print(mode,name,res['exact'],res['upper_ceil_42'],res['index_or_shift'],res['coeff_sha256'],flush=True)
                results.append(res)
                profiles.append(coeff.read_bytes())
            a,b=results
            require(Fraction(a['exact'])==baseline and a['sum']==b['sum'],'baseline/mass')
            delta=baseline-Fraction(b['exact'])
            require(delta>0,'no gain')
            x,y=read(directory/parent),read(directory/'candidate.u64')
            # Convolving the sum gives the cross term by polarization.
            # The denominator for the overlap sum doubles with its heights.
            prior_name='initial-1a' if mode=='sidon' else 'initial-1b'
            prior=json.loads((ROOT/'reports'/(prior_name+'.json')).read_text())
            extra=Fraction(prior['exact'])-Fraction(b['exact'])
            require(extra>0,'candidate must beat the original PR')
            print('decrease from first PR version',str(extra),float(extra))
            summed=work/'sum.u64'
            summed.write_bytes(array('Q',(i+j for i,j in zip(x,y))).tobytes())
            D=2*b['denominator'] if mode=='overlap' else None
            cross_check=verify(mode,summed,coeff,denominator=D,expect_n=n)
            if args.gmp:
                subprocess.run([str(V/'square'),str(summed),str(alt),str(D or 0)],check=True)
                require(filecmp.cmp(coeff,alt,shallow=False),'summed profile mismatch')
            h=coeff.read_bytes()
            def word(data,k):
                return int.from_bytes(data[k:k+16],'little')
            L=max(word(h,k)-word(profiles[0],k)-word(profiles[1],k) for k in range(0,len(h),16))
            print('mixed maximum',L,'margin',2*a['peak']-L,'sum digest',cross_check['coeff_sha256'])
            reduction=a['peak']-b['peak']
            print('strict decrease',str(delta),float(delta),'changed cells',sum(i!=j for i,j in zip(x,y)))
            print('raw decrease',reduction,'segment below reference for 0<t<=1',L<=2*a['peak'])
    print('PASS: four arrays, both sums and all four strict improvements.')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--gmp',action='store_true',help='also compare every coefficient against a GMP packed product')
    audit(p.parse_args())
