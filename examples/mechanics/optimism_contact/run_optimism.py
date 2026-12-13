"""
Run the mesh on mesh contact examples of OptimiSM and write their results to
reference/<name>.

    python run_optimism.py <path to optimism> <work dir> two_body|four_body

The OptimiSM scripts are executed as they are. They raise an error at the first
load step that does not converge, only the steps before it are written.
OptimiSM needs jax < 0.8 and numpy < 2.4 (np.cross of 2D vectors).
"""
import dataclasses
import os
import sys

import numpy as onp

here = os.path.dirname(os.path.abspath(__file__))
root, work_dir, name = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]
# script, loaded node sets, steps between the displacement fields written
script, loaded_sets, stride = {
    'two_body': ('TwoBodyContactOrig.py', ['left2', 'right2'], 1),
    'four_body': ('FourBodyContact.py', ['top4'], 10),
}[name]
example_dir = os.path.join(root, 'examples', 'contact_mesh_on_mesh')
sys.path[:0] = [root, example_dir]
sys.dont_write_bytecode = True
os.makedirs(work_dir, exist_ok=True)
os.chdir(work_dir)

import jax
from optimism import AlSolver, Mechanics, QuadratureRule
from optimism.material import Neohookean

# The scripts predate two changes of OptimiSM: the strain energy takes the
# material properties and QuadratureRule.len is gone. Supply both.
QuadratureRule.len = len
material_props = {}
make_model = Neohookean.create_material_model_functions


def create_material_model_functions(props):
    model = make_model(props)
    material_props[id(model)] = (model, Neohookean.create_material_properties(props))
    return model


def supply_props(create):
    def create_functions(fs, mode, models, *args, **kwargs):
        funcs = create(fs, mode, models, *args, **kwargs)
        if isinstance(models, dict):
            props = {block: material_props[id(model)][1] for block, model in models.items()}
        else:
            props = material_props[id(models)][1]
        energy = funcs.compute_strain_energy
        return dataclasses.replace(funcs, compute_strain_energy=lambda U, Q: energy(U, Q, props))
    return create_functions


Neohookean.create_material_model_functions = create_material_model_functions
Mechanics.create_mechanics_functions = supply_props(Mechanics.create_mechanics_functions)
Mechanics.create_multi_block_mechanics_functions = supply_props(Mechanics.create_multi_block_mechanics_functions)

steps = []
al_solve = AlSolver.augmented_lagrange_solve


def recorded_solve(objective, x, p, *args, **kwargs):
    x = al_solve(objective, x, p, *args, **kwargs)
    steps.append((x, p, onp.array(objective.lam), onp.array(objective.constraint(x)), onp.array(objective.kappa)))
    print('finished step', len(steps), file=sys.stderr, flush=True)
    return x


AlSolver.augmented_lagrange_solve = recorded_solve

path = os.path.join(example_dir, script)
env = {'__name__': '__main__', '__file__': path}
try:
    exec(compile(open(path).read(), path, 'exec'), env)
except NameError as error:
    print('stopped after step', len(steps), error, file=sys.stderr)

app = env['app']
mesh = app.mesh
state = app.mechFuncs.compute_initial_state()
energy = jax.jit(jax.value_and_grad(lambda U: app.mechFuncs.compute_strain_energy(U, state)))
loaded = onp.unique(onp.concatenate([onp.array(mesh.nodeSets[s]) for s in loaded_sets]))

rows, fields, field_steps = [], [], []
for n, (x, p, lam, c, kappa) in enumerate(steps, 1):
    U = env['create_field'](x, p, mesh, app.dofManager)
    W, force = energy(U)
    rows.append([n, float(p[0]), float(W), float(force[loaded, 1].sum()), lam.sum(), (lam > 0).sum(), c.min(), kappa.max()])
    if n % stride == 0 or n == len(steps):
        fields.append(onp.array(U))
        field_steps.append(n)

out = os.path.join(here, 'reference', name)
os.makedirs(out, exist_ok=True)
onp.savetxt(os.path.join(out, 'summary.csv'), rows, fmt='%.16g', delimiter=',', comments='',
            header='step,load_displacement,energy,reaction,contact,n_active,min_gap,max_penalty')
onp.savetxt(os.path.join(out, 'coords.csv'), mesh.coords, fmt='%.17g', delimiter=',')
onp.savetxt(os.path.join(out, 'field_steps.csv'), field_steps, fmt='%d')
onp.array(fields, dtype='<f8').tofile(os.path.join(out, 'displacement.bin'))
onp.savez(os.path.join('.', 'full.npz'), U=onp.array([env['create_field'](s[0], s[1], mesh, app.dofManager) for s in steps]),
          lam=onp.array([s[2] for s in steps]), c=onp.array([s[3] for s in steps]), kappa=onp.array([s[4] for s in steps]),
          conns=onp.array(mesh.conns))
