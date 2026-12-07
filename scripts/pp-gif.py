import argparse
import imageio
import numpy as np
import pyvista as pv


parser = argparse.ArgumentParser(
    prog="pp-gif",
    description="A simple program to make a gif from exodus files"
)

parser.add_argument("--exodus-file")
parser.add_argument("--fps", default=1)
parser.add_argument("--gif-file")
parser.add_argument("--view-xy", action="store_true")
parser.add_argument(
    "--field", default=None,
    help="element variable to color by, e.g. cauchy_stress (averaged over quadrature points)"
)
parser.add_argument(
    "--component", default="YY",
    help="tensor component of --field: XX, YY, ZZ, XY, XZ, YZ or vm (von Mises)"
)
parser.add_argument(
    "--clim", nargs=2, type=float, default=None,
    help="color limits; by default percentiles over all time steps (see --clim-percentile)"
)
parser.add_argument(
    "--clim-percentile", type=float, default=2.0,
    help="default color limits are this percentile and 100 minus it, so a few "
         "stress concentrations do not wash out the rest of the field; 0 gives min and max"
)
args = parser.parse_args()

TENSOR_COMPONENTS = ("XX", "YY", "ZZ", "XY", "XZ", "YZ")


def element_average(mesh, name):
    keys = sorted(k for k in mesh.cell_data.keys() if k.startswith(name + "_"))
    if not keys:
        raise ValueError(f"Element variable '{name}' not found. Available: {list(mesh.cell_data.keys())}")
    return np.mean([np.asarray(mesh.cell_data[k]) for k in keys], axis=0)


def cell_scalar(mesh, field, component):
    if component in TENSOR_COMPONENTS:
        return element_average(mesh, f"{field}_({component})")
    if component == "vm":
        s = {c: element_average(mesh, f"{field}_({c})") for c in TENSOR_COMPONENTS}
        return np.sqrt(0.5 * ((s["XX"] - s["YY"])**2 + (s["YY"] - s["ZZ"])**2 + (s["ZZ"] - s["XX"])**2)
                       + 3.0 * (s["XY"]**2 + s["XZ"]**2 + s["YZ"]**2))
    raise ValueError(f"Unknown component '{component}'")

class GifGenerator:
    def __init__(
        self, 
        exo_file
    ):
        self.reader = pv.get_reader(exo_file)
        self.plotter = pv.Plotter(off_screen=True)

        time_values = self.reader.time_values
        if not time_values:
            # mesh = self.reader.read()
            time_values = [0.]
        
        self.time_values = time_values

    def generate_deforming_mesh_gif(
        self,         
        file_name, 
        displacement_var_name="displ_",
        fps=1,
        view_xy=False,
        field=None,
        component="YY",
        clim=None,
        clim_percentile=2.0
    ):
        n_steps = len(self.time_values)
        print(f"Found {n_steps} time steps")

        # quick check: ensure the nodal variable exists for at least one step
        # read the first time step to inspect arrays
        # self.reader.set_active_time_value(self.time_values[0])
        # mesh0 = self.reader.read()
        # print("Available point (nodal) arrays:", list(mesh0[0][0].point_data.keys()))
        # if var_name not in mesh0[0][0].point_data:
        #     raise ValueError(f"Nodal variable '{var_name}' not found. Available: {list(mesh0.point_data.keys())}")

        # # calculating c lims
        # global_min = np.inf
        # global_max = -np.inf

        # for t in self.time_values:
        #     self.reader.set_active_time_value(t)
        #     mesh = self.reader.read()
        #     data = mesh[0][0].point_data[var_name]

        #     if data is None:
        #         continue

        #     global_min = min(global_min, float(np.nanmin(data)))
        #     global_max = max(global_max, float(np.nanmax(data)))

        #     if not np.isfinite(global_min) or not np.isfinite(global_max):
        #         clim = None
        #         print("Could not compute finite global min/max; using autoscaling.")
        #     else:
        #         clim = (global_min, global_max)

        frames = []
        
        # if component is not None:
        #     var_name = var_name + component
        self.reader.set_active_time_value(self.time_values[0])
        mesh = self.reader.read()
        points = mesh[0][0].points

        # read every step first so the color limits are fixed across frames;
        # per-frame autoscaling would hide a decaying field such as stress relaxation
        meshes = []
        for i, t in enumerate(self.time_values):
            print(f"Reading step {i + 1}/{n_steps} (time value = {t})")
            self.reader.set_active_time_value(t)
            mesh = self.reader.read()[0][0]
            mesh.points = points + mesh.point_data[displacement_var_name]
            if field is not None:
                mesh.cell_data["plot_scalar"] = cell_scalar(mesh, field, component)
            meshes.append(mesh)

        if field is not None and clim is None:
            vals = np.concatenate([m.cell_data["plot_scalar"] for m in meshes])
            clim = tuple(float(x) for x in np.nanpercentile(vals, [clim_percentile, 100.0 - clim_percentile]))
            print(f"Color limits over all steps: {clim}")

        for i, (t, mesh) in enumerate(zip(self.time_values, meshes)):
            print(f"Rendering step {i + 1}/{n_steps} (time value = {t})")
            self.plotter.clear()  # remove previous actors
            if field is None:
                self.plotter.add_mesh(mesh, color="orange", show_edges=True)
            else:
                self.plotter.add_mesh(
                    mesh, scalars="plot_scalar", preference="cell", clim=clim,
                    cmap="viridis", show_edges=False,
                    scalar_bar_args={"title": f"{field} {component}"}
                )
            self.plotter.add_text(f"t = {t:g}", position="upper_left", font_size=12)

            if view_xy:
                self.plotter.view_xy()

            img = self.plotter.screenshot(return_img=True)
            frames.append(img)

        imageio.mimsave(file_name, frames, fps=fps)


gif_gen = GifGenerator(args.exodus_file)
gif_gen.generate_deforming_mesh_gif(
    args.gif_file,
    fps=int(args.fps),
    view_xy=args.view_xy,
    field=args.field,
    component=args.component,
    clim=args.clim,
    clim_percentile=args.clim_percentile
)