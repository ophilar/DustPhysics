"""Research-only matched-accuracy comparison; no runtime backend selection.

A single exact-input expression corpus feeds FLINT Arb, Calcium, Google CR
and iRRAM. Native engines use upstream arithmetic, not local implementations.
Scale each observable to a fixed dimensionless magnitude; compare absolute
error <= 2^-80. Compare cold execution and amortized 100-corpus batches.
"""
import argparse
import ast
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile
import time

TARGET = int(os.environ.get("PRECISION_TARGET_BITS","80"))
if TARGET not in (80,160,320):
    raise ValueError("Supported experiment targets: 80, 160, 320 bits")
BITS = TARGET + 16
START = 1 << (BITS-1).bit_length()
WORKING = 512
REFERENCE_BITS = 1024
PRINT_DIGITS = math.ceil((BITS+16)*math.log10(2))+8
REPETITIONS = 3
BATCHES = 100


def corpus():
    # Independent reference expressions, not alternate production physics.
    d1, d2 = "2.5e-6", "1e-5"
    def slip(d):
        kn=f"(2*66e-9/({d}))"
        return f"(1+{kn}*(1.257+0.4*exp(-1.1/{kn})))"
    def diffusion(d):
        return f"(1.380649e-23*300*{slip(d)}/(3*pi*1.85e-5*({d})))"
    def velocity(d):
        return f"((2690-1.2)*9.81*({d})*({d})*{slip(d)}/(18*1.85e-5))"
    def brownian(a,b):
        return f"(4*pi*(({a}+{b})/2)*({diffusion(a)}+{diffusion(b)}))"
    def settling(a,b):
        return f"(pi*(({a}+{b})/2)*(({a}+{b})/2)*({velocity(b)}-{velocity(a)}))"
    def planck(t):
        w="1e-5"
        return f"(2*6.62607015e-34*299792458*299792458/(({w})*({w})*({w})*({w})*({w})*(exp(6.62607015e-34*299792458/(1.380649e-23*({w})*({t})))-1)))"
    return {
        "collision_ratio":f"{settling(d1,d2)}/{brownian(d1,d2)}/1000",
        "near_equal_settling":f"{settling(d1,'2.500000000000001e-6')}*1e29",
        "thermal_contrast":f"({planck('300.00000000000006')}-{planck('300')})*1e8",
        "orbital_energy": "(1+1+1/1152921504606846976-2/sqrt(1))/2*2305843009213693952",
        "orbital_irrational": "(4+9+16)/2-50/sqrt(9+16+26)",
        "exact_zero": "sqrt(2)*sqrt(2)-2",
    }


def transform(source, backend):
    """Translate only the trusted fixed corpus's numeric syntax."""
    def visit(node):
        if isinstance(node,ast.Constant) and type(node.value) in (int,float):
            return backend.constant(Fraction(ast.get_source_segment(source,node)))
        if isinstance(node,ast.Name) and node.id=="pi":
            return backend.pi()
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
            return backend.unary("neg",visit(node.operand))
        if isinstance(node,ast.BinOp):
            op={ast.Add:"add",ast.Sub:"sub",ast.Mult:"mul",ast.Div:"div"}.get(type(node.op))
            if op:
                return backend.binary(op,visit(node.left),visit(node.right))
        if isinstance(node,ast.Call) and isinstance(node.func,ast.Name) and node.func.id in ("sqrt","exp") and len(node.args)==1 and not node.keywords:
            return backend.unary(node.func.id,visit(node.args[0]))
        raise ValueError(f"Unsupported benchmark expression: {ast.dump(node)}")
    return visit(ast.parse(source,mode="eval").body)


class NativeSource:
    """Emit only upstream API calls, using exact rational literals."""
    def __init__(self,language):
        self.language=language
    def constant(self,q):
        return f'q("{q.numerator}","{q.denominator}")'
    def pi(self):
        return {"java":"CR.PI","irram":"pi()"}[self.language]
    def unary(self,op,a):
        if self.language=="java":
            return f"({a}).{ {'neg':'negate'}.get(op,op) }()"
        return f"(-({a}))" if op=="neg" else f"{op}({a})"
    def binary(self,op,a,b):
        if self.language=="java":
            method={"add":"add","sub":"subtract","mul":"multiply","div":"divide"}[op]
            return f"({a}).{method}({b})"
        return f"(({a}){ {'add':'+','sub':'-','mul':'*','div':'/'}[op] }({b}))"


class FlintSource:
    """Generate native calls for the same expression tree in either FLINT domain."""
    def __init__(self,domain):
        self.domain=domain
        self.lines=[]
        self.names=[]
    def new(self,operation):
        name=f"v{len(self.names)}"
        self.names.append(name)
        context=",ctx" if self.domain=="ca" else ""
        self.lines.extend((f"{self.domain}_t {name}; {self.domain}_init({name}{context});",operation.format(name=name)))
        return name
    def constant(self,q):
        tail="ctx" if self.domain=="ca" else "prec"
        return self.new('q({name},"'+str(q.numerator)+'","'+str(q.denominator)+'",'+tail+');')
    def pi(self):
        return self.new("ca_pi({name},ctx);" if self.domain=="ca" else "arb_const_pi({name},prec);")
    def operation(self,op,args):
        tail=",ctx" if self.domain=="ca" else ("" if op=="neg" else ",prec")
        return self.new(self.domain+"_"+op+"({name},"+",".join(args)+tail+");")
    def unary(self,op,a):
        return self.operation(op,[a])
    def binary(self,op,a,b):
        return self.operation(op,[a,b])
    def cleanup(self):
        context=",ctx" if self.domain=="ca" else ""
        return [f"{self.domain}_clear({v}{context});" for v in reversed(self.names)]


class Numeric:
    def __init__(self,kind):
        self.kind=kind
    def constant(self,q):
        if self.kind=="float":
            return float(q)
        from flint import arb,fmpq
        return arb(fmpq(q.numerator,q.denominator))
    def pi(self):
        if self.kind=="float":
            return math.pi
        from flint import arb
        return arb.pi()
    def unary(self,op,a):
        if op=="neg":
            return -a
        return getattr(math,op)(a) if self.kind=="float" else getattr(a,op)()
    def binary(self,op,a,b):
        import operator
        return {"add":operator.add,"sub":operator.sub,"mul":operator.mul,"div":operator.truediv}[op](a,b)


def emit(language,path):
    if language=="java":
        lines=['import com.hp.creals.CR;', 'import java.math.BigInteger;',
               'public class PrecisionCases {',
               'static CR q(String n,String d) { return CR.valueOf(new BigInteger(n)).divide(CR.valueOf(new BigInteger(d))); }',
               'public static void main(String[] args) {',
               'for (int i=0; i<Integer.parseInt(args[0]); ++i) {']
        for name,source in corpus().items():
            expr=transform(source,NativeSource(language))
            lines.append(f'System.out.println("{name} "+({expr}).get_appr(-{BITS}));')
        lines += ['}', '}', '}']
    elif language in ("calcium","native-arb"):
        calcium=language=="calcium"
        domain="ca" if calcium else "arb"
        context="ca_ctx_t ctx" if calcium else "slong prec"
        setter="ca_set_fmpq(x,r,ctx)" if calcium else "arb_set_fmpq(x,r,prec)"
        lines=['#include <stdio.h>', '#include <stdlib.h>', '#include <flint/ca.h>', '#include <flint/acb.h>', '#include <flint/fmpq.h>',
               f'static void q({domain}_t x,const char *n,const char *d,{context}) {{',
               'fmpq_t r; fmpq_init(r); fmpz_set_str(fmpq_numref(r),n,10); fmpz_set_str(fmpq_denref(r),d,10); fmpq_canonicalise(r); '+setter+'; fmpq_clear(r); }',
               'int main(int argc,char **argv) {',
               'if(argc!=2) return 2; for(int i=0;i<atoi(argv[1]);++i) {']
        for name,source in corpus().items():
            backend=FlintSource(domain)
            result=transform(source,backend)
            if calcium:
                lines.extend(['{ ca_ctx_t ctx; ca_ctx_init(ctx); acb_t out; acb_init(out);',*backend.lines,
                              'int ok=0;',
                              f'for(slong prec={START};prec<={WORKING};prec*=2) {{ ca_get_acb(out,{result},prec,ctx);',
                              f'if(acb_is_finite(out) && arb_contains_zero(acb_imagref(out)) && mag_cmp_2exp_si(arb_radref(acb_realref(out)),-{BITS})<=0) {{ ok=1; break; }} }}',
                              'if(!ok) { fprintf(stderr,"Calcium enclosure failed\\n"); return 1; }',
                              f'printf("{name} "); arb_printn(acb_realref(out),{PRINT_DIGITS},0); puts("");',
                              *backend.cleanup(),'acb_clear(out); ca_ctx_clear(ctx); }'])
            else:
                lines.extend([f'for(slong prec={START};prec<={WORKING};prec*=2) {{',*backend.lines,
                              f'int ok=arb_is_finite({result}) && mag_cmp_2exp_si(arb_radref({result}),-{BITS})<=0;',
                              f'if(ok) {{ printf("{name} "); arb_printn({result},{PRINT_DIGITS},0); puts(""); }}',
                              *backend.cleanup(),'if(ok) break;',
                              f'if(prec=={WORKING}) {{ fprintf(stderr,"Arb precision exhausted\\n"); return 1; }} }}'])
        lines+=['}', 'flint_cleanup(); return 0; }']
    else:
        lines=['#include <iRRAM/lib.h>', '#include <cstdlib>', 'using namespace iRRAM;',
               'REAL q(const char* n,const char* d) { return REAL(INTEGER(n))/REAL(INTEGER(d)); }',
               'int evaluate(const int &dummy) {']
        for name,source in corpus().items():
            expr=transform(source,NativeSource(language))
            lines.append(f'cout << "{name} " << swrite(scale({expr},{BITS}).as_INTEGER()) << "\\n";')
        lines += ['return 0; }', 'int main(int argc,char **argv) {',
                  'if(argc!=2) return 2; int batches=std::atoi(argv[1]);',
                  'iRRAM_initialize(1,argv); for(int i=0;i<batches;++i) if(iRRAM_exec(evaluate,0)) return 1; return 0; }']
    Path(path).write_text("\n".join(lines)+"\n",encoding="utf-8")


def python_candidate(name):
    from flint import arb,ctx
    if name=="binary64":
        return {key:repr(transform(s,Numeric("float"))) for key,s in corpus().items()}
    # Reevaluate the identical expression until the absolute accuracy gate
    # is met; no dependency on the private production precision controller.
    with ctx.workprec(WORKING):
        tolerance=arb(2)**(-BITS)
        answer={}
        for key,s in corpus().items():
            for bits in (bits for bits in (128,256,512) if bits>=START):
                with ctx.workprec(bits):
                    value=transform(s,Numeric("arb"))
                if value.is_finite() and value.rad()<=tolerance:
                    answer[key]=str(value)
                    break
            else:
                raise ArithmeticError(f"Arb precision exhausted for {key}")
        return answer


def check(candidate,command):
    from flint import arb,ctx,fmpq
    # The reference uses 1024-bit Arb evaluation of independent expressions.
    # The nominal collision case also agrees with the retained rational witness.
    with ctx.workprec(REFERENCE_BITS):
        reference={key:transform(s,Numeric("arb")) for key,s in corpus().items()}
        import runpy
        witness=runpy.run_path(str(Path(__file__).resolve().parents[1]/"reference/rational_collision_enclosure.py"))
        lo,hi=witness["ratio"]
        rational=arb(fmpq(lo.numerator,lo.denominator)).union(arb(fmpq(hi.numerator,hi.denominator)))/1000
        if not reference["collision_ratio"].overlaps(rational):
            raise ArithmeticError("High precision reference disagrees with rational witness")
        tolerance=arb(2)**(-TARGET)
        if any(not v.is_finite() or v.rad()>tolerance/1024 for v in reference.values()):
            raise ArithmeticError("Reference accuracy insufficient")
        measurements={}
        qualified=True
        for batches in (1,BATCHES):
            timings=[]; rss=[]; worst={key:arb(0) for key in reference}
            for _ in range(REPETITIONS):
                with tempfile.TemporaryDirectory() as tmp:
                    measurement=Path(tmp)/"rss.txt"
                    start=time.perf_counter()
                    result=subprocess.run(["/usr/bin/time","-f","%M","-o",str(measurement),*command,str(batches)],
                                          check=False,capture_output=True,text=True,timeout=60)
                    if result.returncode:
                        raise RuntimeError(f"Candidate exit {result.returncode}: {result.stderr[-4000:]}")
                    timings.append(time.perf_counter()-start)
                    rss.append(int(measurement.read_text().strip()))
                if candidate in ("google-cr","irram","calcium","native-arb"):
                    rows=[line.split(maxsplit=1) for line in result.stdout.splitlines() if line.strip()]
                    expected=list(reference)*batches
                    if [key for key,_ in rows]!=expected:
                        raise ValueError("Missing, duplicated or reordered native observables")
                    records=[dict(rows[i:i+len(reference)]) for i in range(0,len(rows),len(reference))]
                else:
                    records=json.loads(result.stdout)
                if len(records)!=batches:
                    raise ValueError("Incorrect number of benchmark batches")
                for rows in records:
                    if rows.keys()!=reference.keys():
                        raise ValueError("Missing or extra benchmark observables")
                    for key,value in rows.items():
                        if candidate in ("google-cr","irram"):
                            actual=arb(fmpq(int(value),2**BITS),arb(2)**(1-BITS))
                        elif candidate=="binary64":
                            actual=Numeric("arb").constant(Fraction(float(value)))
                        else:
                            actual=arb(value)
                        error=abs(actual-reference[key]).upper()
                        if not error.is_finite():
                            raise ArithmeticError(f"Non-finite error for {key}")
                        if error>worst[key]:
                            worst[key]=error
            passed=all(err<=tolerance for err in worst.values())
            qualified &= passed
            measurements[str(batches)]={"median_seconds":statistics.median(timings),
                                       "amortized_seconds_per_corpus":statistics.median(timings)/batches,
                                       "peak_rss_kib":max(rss),"qualified":passed,
                                       "worst_absolute_error_bounds":{key:str(err) for key,err in worst.items()}}
        report={"candidate":candidate,"target_absolute_bits":TARGET,"platform":platform.platform(),
                "qualified":qualified,"measurements":measurements,
                "requested_output_bits":BITS,"working_precision_limit":WORKING,
                "reference_bits":REFERENCE_BITS,
                "scope":"Repeated fresh expressions and verified output; includes process startup, parsing and serialization. Not isolated kernel timing or GPU throughput."}
        print(json.dumps(report,indent=2))
        if candidate!="binary64" and not qualified:
            raise SystemExit("Candidate did not meet the matched-accuracy gate")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    e=sub.add_parser("emit");e.add_argument("language",choices=("java","irram","calcium","native-arb"));e.add_argument("path")
    v=sub.add_parser("evaluate");v.add_argument("candidate",choices=("arb","binary64"));v.add_argument("batches",type=int)
    c=sub.add_parser("compare");c.add_argument("candidate",choices=("arb","native-arb","calcium","binary64","google-cr","irram"))
    c.add_argument("command",nargs=argparse.REMAINDER)
    a=p.parse_args()
    if a.mode=="emit":
        emit(a.language,a.path)
    elif a.mode=="evaluate":
        print(json.dumps([python_candidate(a.candidate) for _ in range(a.batches)]))
    else:
        if a.candidate in ("calcium","native-arb","google-cr","irram") and not a.command:
            p.error("Native candidate requires a compiled executable command")
        command=a.command or [sys.executable,"-m","benchmarks.precision_comparison","evaluate",a.candidate]
        check(a.candidate,command)

if __name__=="__main__":
    main()
