# SPDX-License-Identifier: GPL-3.0-or-later
"""Assemblies (.sldasm): every component placed from the display meshes SolidWorks stores (in the assembly, or in the parts'
own .sldprt next to it): sub-assemblies, suppressed components left out, hidden ones hidden, colours and transparency.
Display meshes only."""
import math
import os

import bmesh
import bpy
from bpy_extras.io_utils import ImportHelper
from mathutils import Matrix

from . import assembly, reader


def _linear(c):
    return c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4


def material(rgba):
    """Material of one CAD colour (sRGB and opacity from 0 to 1), shared by every part that uses it."""
    r, g, b, a = rgba
    name = "CAD #%02X%02X%02X" % tuple(round(c * 255) for c in (r, g, b)) + (f" {round(a * 100)}%" if a < 1 else "")
    mat = bpy.data.materials.get(name)
    if mat is not None:
        return mat
    mat = bpy.data.materials.new(name)
    col = (_linear(r), _linear(g), _linear(b), a)
    mat.diffuse_color = col
    try:
        if not mat.use_nodes:
            mat.use_nodes = True
    except AttributeError:   # always on in recent versions
        pass
    bsdf = next((n for n in mat.node_tree.nodes if n.type == 'BSDF_PRINCIPLED'), None) if mat.node_tree else None
    if bsdf is not None:
        bsdf.inputs["Base Color"].default_value = col
        bsdf.inputs["Alpha"].default_value = a
    if a < 1:
        mat.surface_render_method = 'BLENDED'
    return mat


def collections(parent, root):
    """One collection per assembly and sub-assembly, nested like the tree, holding its empty and its parts: hiding or
    excluding a collection hides the whole group. The empties keep the positions."""
    def move(ob, coll):
        if coll not in ob.users_collection:
            coll.objects.link(ob)
        for c in list(ob.users_collection):
            if c != coll:
                c.objects.unlink(ob)

    def walk(ob, coll):
        if ob.get("cad_assembly"):
            new = bpy.data.collections.new(ob.name)
            coll.children.link(new)
            coll = new
        move(ob, coll)
        for c in ob.children:
            walk(c, coll)
    walk(root, parent)


def faces_mesh(name, F, merge=True, smooth_angle=math.radians(30)):
    """Mesh of display faces [(vertices, normals, strip lengths)] in the file's frame (Y up, metres); None without a valid triangle."""
    verts, tris = [], []
    for v, n, lens in F:
        base = len(verts)
        verts += [(v[i], v[i + 1], v[i + 2]) for i in range(0, len(v), 3)]
        tris += [(base + a, base + b, base + c) for a, b, c in reader.triangles(v, n, lens)]
    ok = [all(math.isfinite(c) for c in p) for p in verts]   # damaged file: never a NaN or a missing point in Blender
    tris = [t for t in tris if all(0 <= i < len(verts) and ok[i] for i in t) and len(set(t)) == 3]
    if not tris:
        return None
    me = bpy.data.meshes.new(name)
    me.from_pydata(verts, [], tris)
    me.validate(clean_customdata=False)
    if merge:
        bm = bmesh.new()
        bm.from_mesh(me)
        bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=1e-6)
        bm.to_mesh(me)
        bm.free()
    me.shade_smooth()
    me.set_sharp_from_angle(angle=smooth_angle)
    return me


def load_assembly(context, path, merge=True, smooth_angle=math.radians(30), use_collections=True, colours=True):
    """A .sldasm with its components placed under one empty: (root, stats). stats: parts, instances, from_parts (parts read from
    their own .sldprt), missing (components whose mesh was not found), subs_missing (sub-assemblies not readable)."""
    top = assembly.read(path)
    stats = dict(parts=0, instances=0, missing=[], subs_missing=[], from_parts=0)
    cache = {}

    def empty(name, is_asm):
        ob = bpy.data.objects.new(name, None)
        ob.empty_display_size = 0.02
        if is_asm:
            ob["cad_assembly"] = True
        context.collection.objects.link(ob)
        return ob

    def place(parent, asm, model, stack):
        for ref in model.refs:
            if ref.suppressed:
                continue
            target = asm.models.get(ref.model)
            if target is None:
                stats["missing"].append(ref.label)
                continue
            if target.kind == "ASSEMBLY":
                ob = empty(ref.label, True)
                src, sub = asm, target
                if not target.refs:   # components only in the sub-assembly's own file
                    found = asm.sub(target)
                    src, sub = (found, found.models[found.top]) if found else (None, None)
                if sub is None or (src.path, sub.id) in stack:
                    stats["subs_missing"].append(ref.label)
                else:
                    place(ob, src, sub, stack | {(src.path, sub.id)})
            else:
                key = (asm.path, target.id)
                if key not in cache:   # one mesh per part, shared by all its instances
                    F, rgba = asm.meshes.get(target.id), asm.colours.get(target.id)
                    if not F:   # no mesh in the assembly: the part's own file, if it is next to it
                        own = asm.part(target)
                        if own:
                            F, rgba = own[0], own[1]
                            stats["from_parts"] += 1
                    cache[key] = faces_mesh(target.name, F, merge, smooth_angle) if F else None
                    if cache[key] is not None and rgba and colours:
                        cache[key].materials.append(material(rgba))
                    stats["parts"] += cache[key] is not None
                if cache[key] is None:
                    stats["missing"].append(ref.label)
                    continue
                ob = bpy.data.objects.new(ref.label, cache[key])
                context.collection.objects.link(ob)
                ob["cad_config"] = ref.config
                stats["instances"] += 1
            ob.parent = parent
            ob.matrix_parent_inverse.identity()
            ob.matrix_basis = Matrix(ref.matrix)
            if ref.hidden:
                ob.hide_set(True)
                ob.hide_render = True

    model = top.models[top.top]
    root = empty(model.name, True)
    root.matrix_basis = Matrix.Translation(context.scene.cursor.location) @ Matrix.Rotation(math.pi / 2, 4, "X")   # Y up -> Z up
    place(root, top, model, {(top.path, model.id)})
    if use_collections:
        collections(context.collection, root)
    for o in context.selected_objects:
        o.select_set(False)
    root.select_set(True)
    context.view_layer.objects.active = root
    return root, stats


class IMPORT_OT_sldasm(bpy.types.Operator, ImportHelper):
    """Import .sldasm assembly files: every component placed, from the display meshes stored by SolidWorks"""
    bl_idname = "import_scene.sldasm"
    bl_label = "Import SLDASM"
    bl_options = {'REGISTER', 'UNDO', 'PRESET'}

    filename_ext = ".sldasm"
    filter_glob: bpy.props.StringProperty(default="*.sldasm;*.SLDASM;*.SldAsm", options={'HIDDEN'})
    files: bpy.props.CollectionProperty(type=bpy.types.OperatorFileListElement, options={'HIDDEN', 'SKIP_SAVE'})
    directory: bpy.props.StringProperty(subtype='DIR_PATH', options={'HIDDEN', 'SKIP_SAVE'})
    merge: bpy.props.BoolProperty(name="Merge Faces", description="Join the faces of each part into one closed mesh", default=True)
    smooth_angle: bpy.props.FloatProperty(name="Sharp Edges Above", description="Edges sharper than this stay sharp, the others are smoothed",
                                          subtype='ANGLE', default=math.radians(30), min=0, max=math.pi)
    colours: bpy.props.BoolProperty(name="Colours", description="The colour of each part (from its material) as a material, transparency included", default=True)
    collections: bpy.props.BoolProperty(name="Collections per Assembly", description="Each assembly and sub-assembly also gets its own "
                                        "collection, nested like the tree: hide or exclude a collection to hide the whole group", default=True)

    def execute(self, context):
        paths = [os.path.join(self.directory, f.name) for f in self.files if f.name] or [self.filepath]
        done = 0
        for p in paths:
            name = os.path.basename(p)
            try:
                _root, st = load_assembly(context, p, self.merge, self.smooth_angle, self.collections, self.colours)
            except Exception as e:   # noqa: BLE001 — unreadable file: reported, the others go on
                msg = str(e) if isinstance(e, reader.FormatError) else f"{type(e).__name__}: {e}"
                self.report({'WARNING'}, f"{name}: {msg}")
                continue
            done += 1
            if st["missing"]:
                self.report({'WARNING'}, f"{name}: no mesh for {len(st['missing'])} component(s), in the assembly or in a part file next "
                            f"to it: {', '.join(st['missing'][:5])}" + ("…" if len(st["missing"]) > 5 else ""))
            if st["subs_missing"]:
                self.report({'WARNING'}, f"{name}: sub-assembly file not found next to it for {', '.join(st['subs_missing'][:5])}")
        if not done:
            return {'CANCELLED'}
        self.report({'INFO'}, f"{done} assembl{'y' if done == 1 else 'ies'} imported")
        return {'FINISHED'}

    def draw(self, context):
        lay = self.layout
        lay.use_property_split = True
        lay.prop(self, "merge")
        lay.prop(self, "smooth_angle")
        lay.prop(self, "colours")
        lay.prop(self, "collections")


class IO_FH_sldasm(bpy.types.FileHandler):
    bl_idname = "IO_FH_sldasm"
    bl_label = "SLDASM"
    bl_import_operator = "import_scene.sldasm"
    bl_file_extensions = ".sldasm;.SLDASM"

    @classmethod
    def poll_drop(cls, context):
        return context.area is not None and context.area.type == 'VIEW_3D'
