"""Research-only matched-accuracy comparison; no runtime backend selection.

A single exact-input expression corpus feeds FLINT Arb, Calcium, Google CR
and iRRAM. Native engines use upstream arithmetic, not local implementations.
Scale each observable to a fixed dimensionless magnitude; compare absolute
error <= 2^-80. Timings measure cold complete subprocesses including startup.
"""
import argparse
import ast
from fractions import Fraction
import json
import math
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile
import time

BITS = 96
TARGET = 80
WORKING = 512
REPETITIONS = 3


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
        if self.language=="java":
            return f'q("{q.numerator}","{q.denominator}")'
        if self.language=="irram":
            return f'q("{q.numerator}","{q.denominator}")'
        return f"({q.numerator}/{q.denominator})"
    def pi(self):
        return {"java":"CR.PI","irram":"pi()","flint":"pi"}[self.language]
    def unary(self,op,a):
        if self.language=="java":
            return f"({a}).{ {'neg':'negate'}.get(op,op) }()"
        return f"(-({a}))" if op=="neg" else f"{op}({a})"
    def binary(self,op,a,b):
        if self.language=="java":
            method={"add":"add","sub":"subtract","mul":"multiply","div":"divide"}[op]
            return f"({a}).{method}({b})"
        return f"(({a}){ {'add':'+','sub':'-','mul':'*','div':'/'}[op] }({b}))"


class CalciumSource:
    """Emit direct, supported FLINT C calls with deterministic cleanup."""
    def __init__(self):
        self.lines=[]
        self.names=[]
    def new(self,operation):
        name=f"v{len(self.names)}"
        self.names.append(name)
        self.lines.extend((f"ca_t {name}; ca_init({name},ctx);",operation.format(name=name)))
        return name
    def constant(self,q):
        return self.new('q({name},"'+str(q.numerator)+'","'+str(q.denominator)+'",ctx);')
    def pi(self):
        return self.new("ca_pi({name},ctx);")
    def unary(self,op,a):
        return self.new("ca_"+op+"({name},"+a+",ctx);")
    def binary(self,op,a,b):
        return self.new("ca_"+op+"({name},"+a+","+b+",ctx);")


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
               'public static void main(String[] args) {']
        for name,source in corpus().items():
            expr=transform(source,NativeSource(language))
            lines.append(f'System.out.println("{name} "+({expr}).get_appr(-{BITS}));')
        lines += ['}', '}']
    elif language=="calcium":
        lines=['#include <stdio.h>', '#include <flint/ca.h>', '#include <flint/acb.h>', '#include <flint/fmpq.h>',
               'static void q(ca_t x,const char *n,const char *d,ca_ctx_t ctx) {',
               'fmpq_t r; fmpq_init(r); fmpz_set_str(fmpq_numref(r),n,10); fmpz_set_str(fmpq_denref(r),d,10); fmpq_canonicalise(r); ca_set_fmpq(x,r,ctx); fmpq_clear(r); }',
               'int main(void) {']
        for name,source in corpus().items():
            backend=CalciumSource()
            result=transform(source,backend)
            lines.extend(['{ ca_ctx_t ctx; ca_ctx_init(ctx); acb_t out; acb_init(out);',*backend.lines,
                          f'ca_get_acb(out,{result},{WORKING},ctx);',
                          'if (!acb_is_finite(out) || !arb_contains_zero(acb_imagref(out))) { fprintf(stderr,"Calcium enclosure failed\\n"); return 1; }',
                          f'printf("{name} "); arb_printn(acb_realref(out),60,0); puts("");',
                          *(f'ca_clear({v},ctx);' for v in reversed(backend.names)),
                          'acb_clear(out); ca_ctx_clear(ctx); }'])
        lines+=['flint_cleanup(); return 0; }']
    else:
        lines=['#include <iRRAM.h>', 'using namespace iRRAM;',
               'REAL q(const char* n,const char* d) { return REAL(INTEGER(n))/REAL(INTEGER(d)); }',
               'void compute() {']
        for name,source in corpus().items():
            expr=transform(source,NativeSource(language))
            lines.append(f'cout << "{name} " << swrite(scale({expr},{BITS}).as_INTEGER()) << "\\n";')
        lines += ['}']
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
            for bits in (128,256,512):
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
    # The reference uses 512-bit Arb evaluation of independent expressions.
    # The nominal collision case also agrees with the retained rational witness.
    with ctx.workprec(WORKING):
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
        timings=[]; rss=[]; runs=[]
        for _ in range(REPETITIONS):
            with tempfile.TemporaryDirectory() as tmp:
                measurement=Path(tmp)/"rss.txt"
                start=time.perf_counter()
                result=subprocess.run(["/usr/bin/time","-f","%M","-o",str(measurement),*command],
                                      check=False,capture_output=True,text=True,timeout=60)
                if result.returncode:
                    raise RuntimeError(f"Candidate exit {result.returncode}: {result.stderr[-4000:]}")
                timings.append(time.perf_counter()-start)
                rss.append(int(measurement.read_text().strip()))
            if candidate in ("google-cr","irram"):
                rows=dict(line.split() for line in result.stdout.splitlines() if line.strip())
                # Google CR get_appr(-p) guarantees <1 unit; iRRAM scaled
                # as_INTEGER rounds with <1 unit error. Two units are a
                # conservative enclosure for either result.
                values={key:arb(fmpq(int(value),2**BITS),arb(2)**(1-BITS)) for key,value in rows.items()}
            elif candidate=="calcium":
                values={key:arb(value) for key,value in (line.split(maxsplit=1) for line in result.stdout.splitlines() if line.strip())}
            else:
                rows=json.loads(result.stdout)
                if candidate=="binary64":
                    values={key:Numeric("arb").constant(Fraction(float(value))) for key,value in rows.items()}
                else:
                    values={key:arb(value) for key,value in rows.items()}
            if values.keys()!=reference.keys():
                raise ValueError("Missing or extra benchmark observables")
            errors={key:abs(values[key]-ref).upper() for key,ref in reference.items()}
            runs.append({key:{"value":str(values[key]),"absolute_error_bound":str(err),
                              "qualified":bool(err<=tolerance)} for key,err in errors.items()})
        qualified=all(row["qualified"] for run in runs for row in run.values())
        report={"candidate":candidate,"target_absolute_bits":TARGET,"platform":platform.platform(),
                "median_cold_seconds":statistics.median(timings),"peak_rss_kib":max(rss),
                "qualified":qualified,"runs":runs,
                "scope":"Fixed normalized scalar expressions; cold process comparison, not CFD/GPU throughput"}
        print(json.dumps(report,indent=2))
        if candidate!="binary64" and not qualified:
            raise SystemExit("Candidate did not meet the matched-accuracy gate")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    e=sub.add_parser("emit");e.add_argument("language",choices=("java","irram","calcium"));e.add_argument("path")
    v=sub.add_parser("evaluate");v.add_argument("candidate",choices=("arb","binary64"))
    c=sub.add_parser("compare");c.add_argument("candidate",choices=("arb","calcium","binary64","google-cr","irram"))
    c.add_argument("command",nargs=argparse.REMAINDER)
    a=p.parse_args()
    if a.mode=="emit":
        emit(a.language,a.path)
    elif a.mode=="evaluate":
        print(json.dumps(python_candidate(a.candidate)))
    else:
        if a.candidate in ("calcium","google-cr","irram") and not a.command:
            p.error("Native candidate requires a compiled executable command")
        command=a.command or [sys.executable,"-m","benchmarks.precision_comparison","evaluate",a.candidate]
        check(a.candidate,command)

if __name__=="__main__":
    main()
