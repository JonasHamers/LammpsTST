"""Import one LammpsTST snapshot from Blender's Scripting workspace."""
from array import array
from colorsys import hsv_to_rgb
from math import isfinite
from pathlib import Path

import bpy
from mathutils import Vector

# Set this to the full path ending in step_100 (any snapshot extension also works).
# Leave it empty to use the example run when this script is opened from LammpsTST.
SNAPSHOT = ""
LAYER_SPACING = 50.0  # Distance between layer centers in lattice units. Use 1 for a tight stack.
MMP_MAX = None        # None uses the maximum in this snapshot. Set fixed values for a series.
LOX_MAX = None


def snapshot_path():
    if SNAPSHOT:
        return Path(bpy.path.abspath(SNAPSHOT)).expanduser().with_suffix("")
    text = getattr(bpy.context.space_data, "text", None)
    if text and text.filepath:
        folder = Path(bpy.path.abspath(text.filepath)).parent
    else:
        folder = Path(__file__).parent if Path(__file__).is_file() else Path(DEFAULT_PROJECT)
    return folder / "runs" / "20261217_5" / "frames" / "step_100"


def read_lattice(path, value_type):
    with path.open() as stream:
        rows = [list(map(value_type, line.split())) for line in stream if line.strip()]
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError(f"{path.name} must contain a rectangular lattice")
    return rows


def read_network(path):
    atoms, bonds, labels, counts = {}, {}, {}, {}
    section = ""
    bond_count = 0
    with path.open() as stream:
        next(stream)  # LAMMPS title
        for raw in stream:
            line, _, comment = raw.partition("#")
            line = line.strip()
            if not line:
                continue
            fields = line.split()
            if fields[0][0].isalpha():
                section = line
                if section == "Atoms" and comment.strip() not in ("", "molecular"):
                    raise ValueError(f"Expected Atoms # molecular in {path.name}")
            elif not section and len(fields) == 2 and fields[1] in ("atoms", "bonds"):
                counts[fields[1]] = int(fields[0])
            elif section == "Atoms":
                atom_id = int(fields[0])
                if atom_id in atoms:
                    raise ValueError(f"Duplicate atom ID {atom_id} in {path.name}")
                x, y = map(float, fields[3:5])
                if not (isfinite(x) and isfinite(y)):
                    raise ValueError(f"Invalid XY coordinates for atom {atom_id}")
                atoms[atom_id] = (x, y, 0)
            elif section == "Bonds":
                _, kind, first, second = map(int, fields[:4])
                bonds[tuple(sorted((first, second)))] = kind
                bond_count += 1
            elif section == "Bond Type Labels":
                labels[int(fields[0])] = fields[1]

    if len(atoms) != counts.get("atoms") or bond_count != counts.get("bonds"):
        raise ValueError(f"Atom or bond count does not match the header in {path.name}")
    if any(first not in atoms or second not in atoms for first, second in bonds):
        raise ValueError(f"A bond references a missing atom in {path.name}")
    fiber_types = {kind for kind, label in labels.items()
                   if label == "fiber" or label.startswith("fiber_")} if labels else {1}
    return atoms, bonds, fiber_types


def material(name, rgb, roughness=0.43, metallic=0.0, glow=0.0):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    mat.use_nodes = True
    shader = mat.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Base Color"].default_value = mat.diffuse_color
    shader.inputs["Roughness"].default_value = roughness
    shader.inputs["Metallic"].default_value = metallic
    shader.inputs["Emission Color"].default_value = mat.diffuse_color
    shader.inputs["Emission Strength"].default_value = glow
    return mat


def link_object(collection, name, data=None, parent=None):
    obj = bpy.data.objects.new(name, data)
    collection.objects.link(obj)
    obj.parent = parent
    return obj


def layer(scene, name, elevation):
    collection = bpy.data.collections.new(name)
    scene.collection.children.link(collection)
    root = link_object(collection, name + " elevation")
    root.empty_display_size = 3
    root.location.z = elevation
    return collection, root


def mesh_object(collection, parent, name, vertices, faces, materials):
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(vertices, (), faces)
    mesh.update()
    for mat in materials:
        mesh.materials.append(mat)
    return link_object(collection, name, mesh, parent)


def concentration_scale(field, fixed):
    if any(not isfinite(value) for column in field for value in column):
        raise ValueError("PDE values must be finite")
    if fixed is not None:
        if not isfinite(fixed) or fixed <= 0:
            raise ValueError("Fixed PDE maxima must be positive and finite")
        return fixed
    return max(0, max(map(max, field))) or 1.0


def add_pde(collection, root, mmp, lox, mmp_max, lox_max):
    width, height = len(mmp), len(mmp[0])
    image = bpy.data.images.new("MMP teal + LOX violet", width, height, alpha=False, float_buffer=True)
    pixels = array("f")
    # Files store x first. Blender image pixels run along x, starting at the bottom.
    for y in range(height):
        for x in range(width):
            teal = min(1.0, max(0.0, mmp[x][y] / mmp_max)) ** 0.46
            violet = min(1.0, max(0.0, lox[x][y] / lox_max)) ** 0.46
            pixels.extend((0.012 + 0.025 * teal + 0.58 * violet,
                           0.025 + 0.74 * teal + 0.065 * violet,
                           0.050 + 0.48 * teal + 0.68 * violet, 1.0))
    image.pixels.foreach_set(pixels)
    image.update()
    image.pack()

    surface = material("PDE concentrations", (0.08, 0.27, 0.34), glow=0.45)
    nodes = surface.node_tree.nodes
    texture = nodes.new("ShaderNodeTexImage")
    texture.image = image
    texture.interpolation = "Closest"
    texture.extension = "EXTEND"
    coordinates = nodes.new("ShaderNodeTexCoord")
    links = surface.node_tree.links
    links.new(coordinates.outputs["Generated"], texture.inputs["Vector"])
    shader = nodes.get("Principled BSDF")
    links.new(texture.outputs["Color"], shader.inputs["Base Color"])
    links.new(texture.outputs["Color"], shader.inputs["Emission Color"])

    corners = ((0, 0), (width, 0), (width, height), (0, height))
    vertices = [(x, y, z) for z in (-0.5, 0.5) for x, y in corners]
    faces = [(4, 5, 6, 7), (3, 2, 1, 0), (0, 1, 5, 4), (1, 2, 6, 5),
             (2, 3, 7, 6), (3, 0, 4, 7)]
    edge = material("PDE slab edge", (0.035, 0.15, 0.22), metallic=0.25)
    slab = mesh_object(collection, root, "PDE · MMP + LOX", vertices, faces, [surface, edge])
    for face in list(slab.data.polygons)[1:]:
        face.material_index = 1
    slab["MMP display maximum"] = mmp_max
    slab["LOX display maximum"] = lox_max


def add_springs(collection, root, name, segments, radius, mat):
    if not segments:
        return
    curve = bpy.data.curves.new(name, "CURVE")
    curve.dimensions = "3D"
    curve.bevel_depth = radius
    curve.bevel_resolution = 2
    curve.materials.append(mat)
    for first, second in segments:
        spline = curve.splines.new("POLY")
        spline.points.add(1)
        spline.points[0].co = (*first, 1)
        spline.points[1].co = (*second, 1)
    link_object(collection, name, curve, root)


def add_beads(collection, root, name, positions, radius, mat):
    # Batch octahedral beads in one mesh to keep the scene responsive.
    directions = ((1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
    vertices, faces = [], []
    for x, y, z in positions:
        start = len(vertices)
        vertices.extend((x + dx * radius, y + dy * radius, z + dz * radius)
                        for dx, dy, dz in directions)
        for i in range(4):
            first, second = start + i, start + (i + 1) % 4
            faces.extend(((first, second, start + 4), (second, first, start + 5)))
    if faces:
        mesh_object(collection, root, name, vertices, faces, [mat])


def add_ecm(collection, root, atoms, bonds, fiber_types, adhesions):
    fibers, crosslinks = [], []
    for (first, second), kind in bonds.items():
        segments = fibers if kind in fiber_types else crosslinks
        segments.append((atoms[first], atoms[second]))
    add_springs(collection, root, "Fiber springs", fibers, 0.19,
                material("Fiber · antique gold", (0.63, 0.29, 0.045), metallic=0.40, glow=0.15))
    add_springs(collection, root, "Crosslink springs", crosslinks, 0.12,
                material("Crosslink · ice blue", (0.085, 0.40, 0.57), glow=0.23))
    add_beads(collection, root, "Beads", (pos for key, pos in atoms.items() if key not in adhesions),
              0.34, material("Bead · warm ivory", (0.79, 0.55, 0.24), metallic=0.25))
    add_beads(collection, root, "Adhesion beads", (atoms[key] for key in sorted(adhesions)),
              0.50, material("Adhesion · hot pink", (1.0, 0.05, 0.25), glow=1.8))


def add_cpm(collection, root, cells):
    width, height = len(cells), len(cells[0])
    vertices, faces, slots = [], [], []
    vertex_ids, cell_slots, materials = {}, {}, []

    def cell_at(x, y):
        return cells[x][y] if 0 <= x < width and 0 <= y < height else 0

    def add_face(corners, slot):
        indices = []
        for corner in corners:
            if corner not in vertex_ids:
                vertex_ids[corner] = len(vertices)
                vertices.append(corner)
            indices.append(vertex_ids[corner])
        faces.append(indices)
        slots.append(slot)

    bottom, top = -0.5, 0.5
    for x, column in enumerate(cells):
        for y, cell_id in enumerate(column):
            if cell_id <= 0:
                continue
            if cell_id not in cell_slots:
                cell_slots[cell_id] = len(materials)
                hue = (0.04 + (cell_id - 1) * 0.61803398875) % 1
                rgb = hsv_to_rgb(hue, 0.68, 0.83)
                materials.extend((
                    material(f"Cell {cell_id} · face", rgb, roughness=0.34),
                    material(f"Cell {cell_id} · rim", tuple(0.55 * c for c in rgb)),
                ))
            slot = cell_slots[cell_id]
            neighbors = (cell_at(x, y-1), cell_at(x+1, y),
                         cell_at(x, y+1), cell_at(x-1, y))
            corners = ((x, y), (x+1, y), (x+1, y+1), (x, y+1))
            lower = [(*point, bottom) for point in corners]
            upper = [(*point, top) for point in corners]
            add_face(upper, slot + int(any(other != cell_id for other in neighbors)))
            add_face(reversed(lower), slot + 1)
            for i, other in enumerate(neighbors):
                if other <= 0:
                    j = (i + 1) % 4
                    add_face((lower[i], lower[j], upper[j], upper[i]), slot + 1)
    if faces:
        obj = mesh_object(collection, root, "CPM · occupied lattice voxels", vertices, faces, materials)
        obj.data.polygons.foreach_set("material_index", slots)


def stage_scene(scene, width, height):
    studio = bpy.data.collections.new("Camera and lights")
    scene.collection.children.link(studio)
    size = max(width, height)
    target = Vector((width / 2, height / 2, LAYER_SPACING * 0.4))
    camera = link_object(studio, "Layered overview", bpy.data.cameras.new("Layered overview"))
    camera.location = target + Vector((1.1, -1.65, 1.45)) * size
    camera.rotation_euler = (target - camera.location).to_track_quat("-Z", "Y").to_euler()
    camera.data.type = "ORTHO"
    camera.data.clip_end = 10 * size + 4 * LAYER_SPACING
    camera.data.ortho_scale = 1.48 * size + 0.5 * LAYER_SPACING
    scene.camera = camera

    lights = (
        ("Key", (-0.30, -0.45, 1.25), (1.0, 0.81, 0.68), 1050, 0.90),
        ("Fill", (0.7, -0.1, 0.8), (0.52, 0.73, 1.0), 650, 0.95),
        ("Rim", (0.15, 0.85, 1.0), (0.71, 0.84, 1.0), 1100, 0.75),
    )
    for name, offset, color, strength, radius in lights:
        light = link_object(studio, name, bpy.data.lights.new(name, "AREA"))
        light.location = target + Vector(offset) * size
        light.rotation_euler = (target - light.location).to_track_quat("-Z", "Y").to_euler()
        light.data.energy = strength * size * size / 1000
        light.data.color = color
        light.data.shape = "DISK"
        light.data.size = radius * size

    scene.world = bpy.data.worlds.new("Midnight blue")
    scene.world.use_nodes = True
    background = scene.world.node_tree.nodes.get("Background")
    background.inputs["Color"].default_value = (0.023, 0.039, 0.068, 1)
    background.inputs["Strength"].default_value = 0.45
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 32
    scene.cycles.use_denoising = True
    scene.render.resolution_x = 1600
    scene.render.resolution_y = 1400
    scene.render.resolution_percentage = 100
    scene.view_settings.view_transform = "AgX"


def main():
    if not isfinite(LAYER_SPACING) or LAYER_SPACING < 1:
        raise ValueError("LAYER_SPACING must be at least one lattice unit")
    stem = snapshot_path()
    paths = {ext: stem.with_suffix("." + ext) for ext in ("data", "cpm", "mmp", "lox", "adh")}
    missing = [str(paths[ext]) for ext in ("data", "cpm", "mmp", "lox") if not paths[ext].is_file()]
    if missing:
        raise FileNotFoundError("Set SNAPSHOT to the full path to your step. Missing:\n" + "\n".join(missing))
    cells = read_lattice(paths["cpm"], int)
    mmp = read_lattice(paths["mmp"], float)
    lox = read_lattice(paths["lox"], float)
    width, height = len(cells), len(cells[0])
    if any((len(field), len(field[0])) != (width, height) for field in (mmp, lox)):
        raise ValueError("CPM, MMP and LOX lattices must have matching dimensions")
    mmp_max = concentration_scale(mmp, MMP_MAX)
    lox_max = concentration_scale(lox, LOX_MAX)
    atoms, bonds, fiber_types = read_network(paths["data"])
    adhesions = set(map(int, paths["adh"].read_text().split())) if paths["adh"].exists() else set()
    if adhesions - atoms.keys():
        raise ValueError("The .adh file references IDs missing from the .data file")

    scene = bpy.data.scenes.new(f"LammpsTST · {stem.name}")
    pde, pde_root = layer(scene, "PDE · MMP and LOX", 0)
    ecm, ecm_root = layer(scene, "ECM · bead–spring network", LAYER_SPACING)
    cpm, cpm_root = layer(scene, "CPM · cells", 2 * LAYER_SPACING)
    add_pde(pde, pde_root, mmp, lox, mmp_max, lox_max)
    add_ecm(ecm, ecm_root, atoms, bonds, fiber_types, adhesions)
    add_cpm(cpm, cpm_root, cells)
    stage_scene(scene, width, height)
    scene["Snapshot source"] = str(stem)
    if bpy.context.window:
        bpy.context.window.scene = scene

    print(f"{scene.name}: {width} × {height} lattice, {len(atoms)} beads, "
          f"{len(bonds)} spring segments, {len(adhesions)} adhesion beads")
    return scene


DEFAULT_PROJECT = ""  # Filled in for this workspace.

if __name__ == "__main__":
    main()
