from pathlib import Path

import open3d as o3d

# Look beside this script first, then in the folder used by dataInitialization.py.
script_dir = Path(__file__).resolve().parent
input_path = script_dir / "lucy.ply"
if not input_path.is_file():
    input_path = script_dir / "lucy_data" / "lucy.ply"
output_path = script_dir / "Lucy_downsampled_276K.ply"

print(f"Reading {input_path.name}...")
mesh = o3d.io.read_triangle_mesh(str(input_path))
print(f"Input mesh has {len(mesh.triangles):,} triangles.")

# The 276K suffix refers to the target triangle count.
target_triangles = 276100

print(f"Simplifying the mesh to about {target_triangles:,} triangles...")
mesh_smp = mesh.simplify_quadric_decimation(target_number_of_triangles=target_triangles)
print(f"Simplified mesh has {len(mesh_smp.triangles):,} triangles.")

o3d.io.write_triangle_mesh(str(output_path), mesh_smp)
print(f"Saved {output_path.name}.")
