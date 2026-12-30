"""Case generation, CLI parsing, Studio and invalid parameter tests."""
import math
from pathlib import Path
from boltzmannapp import setup, cli, server, accuracy
assert len(setup.METHODS)==10 and len(setup.FULL)==6
for name in setup.METHODS:
    args=['sphere','--method',name,'--mach','1','--alpha','6']
    if name=='VariableSoftSphere':
        args+=['--scattering-alpha','1.4','--diameter','4.11e-10','--omega','.81','--tref','273.15']
    if name=='LennardJones':
        args+=['--epsilon-over-k','119.8','--b-max-sigma','4']
    p=cli.problem(vars(cli.parser().parse_args(args)))
    assert p.input['alpha']==6.
    c=Path(name)
    p.write(str(c))
    text=(c/'constant/boltzmannProperties').read_text()
    assert 'BinaryCollisionModel            '+name+';' in text
    if name=='VariableSoftSphere':
        assert 'Tref 273.15;' in text and 'scatteringAlpha 1.4;' in text
    if name in setup.PAIR:
        assert p.spacing <= (.50 if name=='LennardJones' else .625)*math.sqrt(p.R*min(p.T,p.Tw))
        assert 'epsilonOverK 119.8;' in text and '3.405e-10' in text
        assert ('bMaxSigma 4;' if name=='LennardJones' else 'scatteringAlpha 1.5;') in text
    server_args=server.entries(p.input,'.')
    q=cli.problem(server_args)
    assert p.input==q.input
    assert all(math.isfinite(x) and x>0 for x in p.cost(50))
    print(name,'ok')
for k in [dict(method='LennardJones',gas='He'),dict(method='GeneralizedSoftSphere',b_max_sigma=3.5),
          dict(method='GeneralizedSoftSphere',omega=.81),dict(method='VariableSoftSphere',scattering_alpha=.9),
          dict(method='VariableSoftSphere',scattering_alpha=2.1),dict(method='LennardJones',epsilon_over_k=math.nan),
          dict(method='LennardJones',b_max_sigma=0.),dict(method='LennardJones',scattering_alpha=1.2),
          dict(method='HardSphere',scattering_alpha=1.4),dict(method='GeneralizedSoftSphere',diameter=-1.)]:
    try:setup.Problem(**k)
    except ValueError:continue
    raise AssertionError(k)
print('Invalid parameters rejected OK')
