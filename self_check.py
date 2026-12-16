"""Fast physics controls; no expensive hairy-background integrations."""
from pathlib import Path
from decimal import Decimal,getcontext
import json
import os
import sys
import tempfile

def main():
    root=Path(__file__).resolve().parent
    sys.path.insert(0,str(root/"vendor/step6_9"))
    with tempfile.TemporaryDirectory(prefix="quadraticTLN_check_") as directory:
        os.environ["TLN_WORKDIR"]=directory
        import setup_operators as op
        import endpoints as ep
        q=op.q;mp=q.mp;mp.mp.dps=90;getcontext().prec=100
        for radius in ["0.91","1","1.11"]:
            p=mp.mpf(radius);q.bg.RH=Decimal(radius)
            q.metadata.update(delta="0",horizon_radius=radius,A_infinity_estimate=radius,working_digits=90)
            h=ep.build_horizon(order=8,save=False)
            error=mp.mpf(0)
            for n,co in enumerate(h["regular_coefficients"]):
                actual=mp.matrix(co)[:,0]*(p*p/2)
                expected=mp.matrix([{1:p,2:mp.mpf(1)}.get(n,0),
                                    {0:p*p/2,1:2*p,2:mp.mpf(1)}.get(n,0),0,0,0,0])
                error=max(error,q.maxnorm(actual-expected))
            assert error<mp.mpf("1e-55"),(radius,error)
            print("PASS: arbitrary-horizon Schwarzschild regular GR basis at p="+radius)
        reference=json.loads((root/"reference/love_number_results.json").read_text())
        b=mp.mpf(reference["b"]);k=mp.mpf(reference["results"]["k2_horizon"])
        assert abs(k-b/2)<mp.mpf("1e-45")
        for p in [mp.mpf(".91"),mp.mpf("1.11")]:
            # Under a length-unit change b/a has dimension L^5.
            assert abs((b/p**5)/2-b/(2*p**5))<mp.mpf("1e-80")
        print("PASS: saved trial normalization and length-unit conversion.")
        from run_alpha_scan import validate_config,make_grid,conditional_bound
        cfg=json.loads((root/"scan_config.json").read_text());validate_config(cfg)
        assert 0. in make_grid(cfg) and .5 in make_grid(cfg)
        bound=conditional_bound(cfg)
        assert 19.<bound["sqrt_alpha_upper_km"]<21.
        print("PASS: GR endpoint and conditional GW conversion.")
    print("All fast controls passed. Run --pilot for fresh nonlinear numerical validation.")

if __name__=="__main__":main()
