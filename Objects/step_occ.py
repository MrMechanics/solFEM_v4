import os
import hashlib
import re


def _is_wrong_ocp_package():
    try:
        import ocp  # noqa: F401
    except Exception:
        return False
    try:
        # The wrong "ocp" package exposes node_path and no CAD bindings.
        return hasattr(ocp, "node_path")
    except Exception:
        return False


def _load_occ_bindings():
    """
    Prefer OCP (newer Python support), then pythonocc-core.
    """
    last_error = None
    for backend in ("OCP", "OCC"):
        try:
            if backend == "OCP":
                from OCP.IFSelect import IFSelect_RetDone
                from OCP.STEPControl import STEPControl_Reader
                from OCP.BRepMesh import BRepMesh_IncrementalMesh
                from OCP.BRep import BRep_Tool
                from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_SOLID
                from OCP.TopExp import TopExp_Explorer
                from OCP.TopLoc import TopLoc_Location
                from OCP.TopoDS import TopoDS
                from OCP.GCPnts import GCPnts_QuasiUniformDeflection
                from OCP.BRepAdaptor import BRepAdaptor_Curve

                def cast_face(shape):
                    return TopoDS.Face_s(shape)

                def cast_edge(shape):
                    return TopoDS.Edge_s(shape)

                def cast_solid(shape):
                    return TopoDS.Solid_s(shape)
            else:
                from OCC.Core.IFSelect import IFSelect_RetDone
                from OCC.Core.STEPControl import STEPControl_Reader
                from OCC.Core.BRepMesh import BRepMesh_IncrementalMesh
                from OCC.Core.BRep import BRep_Tool
                from OCC.Core.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_SOLID
                from OCC.Core.TopExp import TopExp_Explorer
                from OCC.Core.TopLoc import TopLoc_Location
                from OCC.Core.TopoDS import topods_Face, topods_Edge, topods_Solid
                from OCC.Core.GCPnts import GCPnts_QuasiUniformDeflection
                from OCC.Core.BRepAdaptor import BRepAdaptor_Curve

                def cast_face(shape):
                    return topods_Face(shape)

                def cast_edge(shape):
                    return topods_Edge(shape)

                def cast_solid(shape):
                    return topods_Solid(shape)

            return {
                "backend": backend,
                "IFSelect_RetDone": IFSelect_RetDone,
                "STEPControl_Reader": STEPControl_Reader,
                "BRepMesh_IncrementalMesh": BRepMesh_IncrementalMesh,
                "BRep_Tool": BRep_Tool,
                "TopAbs_FACE": TopAbs_FACE,
                "TopAbs_EDGE": TopAbs_EDGE,
                "TopAbs_SOLID": TopAbs_SOLID,
                "TopExp_Explorer": TopExp_Explorer,
                "TopLoc_Location": TopLoc_Location,
                "cast_face": cast_face,
                "cast_edge": cast_edge,
                "cast_solid": cast_solid,
                "GCPnts_QuasiUniformDeflection": GCPnts_QuasiUniformDeflection,
                "BRepAdaptor_Curve": BRepAdaptor_Curve,
            }
        except Exception as err:
            last_error = err
            continue
    hint = ""
    if _is_wrong_ocp_package():
        hint = (
            " Detected package 'ocp' (not CAD bindings). "
            "Install 'cadquery-ocp' (module 'OCP') and uninstall 'ocp'."
        )
    raise ImportError(
        f"No OpenCascade bindings available (tried OCP and pythonocc-core): {last_error}.{hint}")


def _shape_cache_key(filename, linear_deflection, angular_deflection):
    abspath = os.path.abspath(filename)
    stat = os.stat(abspath)
    key = (
        f"{abspath}|{stat.st_mtime_ns}|{stat.st_size}|{linear_deflection}|"
        f"{angular_deflection}|multi-v1")
    return hashlib.sha1(key.encode("utf-8")).hexdigest()


def _step_file_stem(filename):
    base = os.path.basename(filename)
    for ext in ('.step', '.STEP', '.stp', '.STP'):
        if base.endswith(ext):
            return base[:-len(ext)]
    return os.path.splitext(base)[0]


def _sanitize_part_name(name):
    name = (name or '').strip()
    if not name:
        return ''
    name = re.sub(r'[^\w\-.]+', '_', name, flags=re.UNICODE)
    name = name.strip('._')
    return name[:80] if name else ''


def _root_label(reader, root_index):
    '''Try to read a product/name label for a STEP root (best effort).'''
    for method in ('RootName', 'Name', 'FileName'):
        fn = getattr(reader, method, None)
        if not callable(fn):
            continue
        try:
            try:
                label = fn(root_index)
            except TypeError:
                label = fn()
            if label is None:
                continue
            text = str(label).strip()
            if text and text not in ('', 'None'):
                clean = _sanitize_part_name(text)
                if clean:
                    return clean
        except Exception:
            continue
    return ''


def _explode_solids(occ, shape):
    solids = []
    exp = occ["TopExp_Explorer"](shape, occ["TopAbs_SOLID"])
    while exp.More():
        solids.append(occ["cast_solid"](exp.Current()))
        exp.Next()
    return solids


def _shape_is_empty(shape):
    if shape is None:
        return True
    try:
        return bool(shape.IsNull())
    except Exception:
        return False


def _append_body_entries(named_shapes, occ, base_label, shape, stem):
    '''Add one or more ``(name, shape)`` entries, splitting compounds into solids.'''
    if _shape_is_empty(shape):
        return
    base_label = _sanitize_part_name(base_label) or stem
    solids = _explode_solids(occ, shape)
    if len(solids) > 1:
        for j, solid in enumerate(solids, start=1):
            label = _sanitize_part_name('%s-%d' % (base_label, j))
            if not label:
                label = '%s-%d' % (stem, len(named_shapes) + 1)
            named_shapes.append((label, solid))
    else:
        named_shapes.append((base_label, shape))


def _reader_nb_roots(reader):
    # OCP: NbRootsForTransfer; pythonocc-core: NbRoots
    if hasattr(reader, 'NbRootsForTransfer'):
        return int(reader.NbRootsForTransfer())
    if hasattr(reader, 'NbRoots'):
        return int(reader.NbRoots())
    return 1


def _reader_transfer_root(reader, root_index):
    '''Transfer one STEP root (1-based index).'''
    if hasattr(reader, 'TransferOneRoot'):
        reader.TransferOneRoot(root_index)
        return
    if hasattr(reader, 'TransferRoot'):
        reader.TransferRoot(root_index)
        return
    raise RuntimeError('STEP reader has no per-root transfer API.')


def _shapes_from_step_reader(occ, reader, filename):
    '''
    Return ``[(part_name, shape), ...]`` - one entry per logical body.
    Uses multiple STEP roots when present; splits compounds by solid.
    '''
    stem = _sanitize_part_name(_step_file_stem(filename)) or 'part'
    n_roots = _reader_nb_roots(reader)
    named_shapes = []

    if n_roots > 1:
        for i in range(1, n_roots + 1):
            _reader_transfer_root(reader, i)
            shape = reader.OneShape()
            label = _root_label(reader, i)
            if not label:
                label = '%s-%d' % (stem, i)
            _append_body_entries(named_shapes, occ, label, shape, stem)
        if named_shapes:
            return named_shapes

    reader.TransferRoots()
    shape = reader.OneShape()
    if _shape_is_empty(shape):
        raise RuntimeError('STEP file produced no geometry.')

    _append_body_entries(named_shapes, occ, stem, shape, stem)
    if named_shapes:
        return named_shapes
    raise RuntimeError('STEP file produced no geometry.')


def _bbox_from_faces(faces):
    if not faces:
        return None
    xs, ys, zs = [], [], []
    for f in faces:
        for _, n in f["g_mesh"]["nodes"].items():
            xs.append(n[0])
            ys.append(n[1])
            zs.append(n[2])
    return {"min": (min(xs), min(ys), min(zs)), "max": (max(xs), max(ys), max(zs))}


def _tessellate_shape_faces(occ, shape, linear_deflection, angular_deflection):
    occ["BRepMesh_IncrementalMesh"](
        shape, linear_deflection, False, angular_deflection, True)

    top_exp_face = occ["TopExp_Explorer"](shape, occ["TopAbs_FACE"])
    faces = []
    face_count = 0
    brep_tool = occ["BRep_Tool"]

    while top_exp_face.More():
        face_count += 1
        face = occ["cast_face"](top_exp_face.Current())
        loc = occ["TopLoc_Location"]()
        try:
            tri = brep_tool.Triangulation(face, loc)
        except Exception:
            tri = brep_tool.Triangulation_s(face, loc)
        if tri is None:
            top_exp_face.Next()
            continue

        transform = loc.Transformation()
        nodes = {}
        for i in range(1, tri.NbNodes() + 1):
            p = tri.Node(i).Transformed(transform)
            nodes[i] = (float(p.X()), float(p.Y()), float(p.Z()))

        elements = {}
        for i in range(1, tri.NbTriangles() + 1):
            t = tri.Triangle(i)
            n1, n2, n3 = t.Get()
            elements[i] = (n1, n2, n3)

        edge_polylines = []
        edge_exp = occ["TopExp_Explorer"](face, occ["TopAbs_EDGE"])
        while edge_exp.More():
            edge = occ["cast_edge"](edge_exp.Current())
            try:
                curve = occ["BRepAdaptor_Curve"](edge)
                discretizer = occ["GCPnts_QuasiUniformDeflection"](
                    curve, linear_deflection)
                if discretizer.IsDone() and discretizer.NbPoints() >= 2:
                    pts = []
                    for j in range(1, discretizer.NbPoints() + 1):
                        p = discretizer.Value(j)
                        pts.append((float(p.X()), float(p.Y()), float(p.Z())))
                    edge_polylines.append(pts)
            except Exception:
                pass
            edge_exp.Next()

        faces.append({
            "id": face_count,
            "type": "occ",
            "g_mesh": {"nodes": nodes, "elements": elements},
            "edge_polylines": edge_polylines,
        })
        top_exp_face.Next()

    return faces


_IMPORT_CACHE = {}


def import_step_tessellated_parts(filename, linear_deflection=0.08, angular_deflection=0.15):
    '''
    Import a STEP file as one tessellated body per part/solid/root.

    Returns a list of dicts:
    ``{"name": str, "faces": [...], "bbox": {...}, "backend": str}``.
    '''
    occ = _load_occ_bindings()
    cache_key = _shape_cache_key(filename, linear_deflection, angular_deflection)
    if cache_key in _IMPORT_CACHE:
        return _IMPORT_CACHE[cache_key]

    reader = occ["STEPControl_Reader"]()
    status = reader.ReadFile(filename)
    if status != occ["IFSelect_RetDone"]:
        raise RuntimeError(f"STEP reader failed for file: {filename}")

    named_shapes = _shapes_from_step_reader(occ, reader, filename)
    backend = occ["backend"]
    parts = []
    for part_name, shape in named_shapes:
        faces = _tessellate_shape_faces(
            occ, shape, linear_deflection, angular_deflection)
        if not faces:
            continue
        parts.append({
            "name": part_name,
            "faces": faces,
            "bbox": _bbox_from_faces(faces),
            "backend": backend,
        })

    if not parts:
        raise RuntimeError(f"No tessellated faces from STEP file: {filename}")

    _IMPORT_CACHE[cache_key] = parts
    return parts


def import_step_tessellated(filename, linear_deflection=0.08, angular_deflection=0.15):
    '''
    Backward-compatible single-body import (first part only if the file has several).
  Prefer :func:`import_step_tessellated_parts` for multi-body STEP files.
    '''
    parts = import_step_tessellated_parts(filename, linear_deflection, angular_deflection)
    first = parts[0]
    return {
        "faces": first["faces"],
        "bbox": first["bbox"],
        "backend": first["backend"],
        "shape": None,
    }
