from pymol import cmd
from pymol.cgo import BEGIN, END, TRIANGLES, NORMAL, VERTEX, COLOR

import os
import math
import tempfile
import re

# Minimal cache: master CGO triangles only (world-space), to bake replicas.
_MASTER_TRI_CACHE = {}


def _fan_triangulate(indices):
    """Triangulate a polygon by fan around the first vertex.
    indices: list of vertex indices (ints)
    returns list of triangle tuples (i0, i1, i2)
    """
    tris = []
    if len(indices) < 3:
        return tris
    i0 = indices[0]
    for k in range(1, len(indices) - 1):
        tris.append((i0, indices[k], indices[k + 1]))
    return tris


def _compute_face_normal(a, b, c):
    """Compute a unit normal for triangle (a,b,c), each a 3-tuple."""
    ux, uy, uz = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
    vx, vy, vz = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
    nx = uy * vz - uz * vy
    ny = uz * vx - ux * vz
    nz = ux * vy - uy * vx
    norm = math.sqrt(nx * nx + ny * ny + nz * nz) or 1.0
    return (nx / norm, ny / norm, nz / norm)


def _parse_obj(path):
    """Very simple OBJ parser for v, vn, f; returns (vertices, normals, faces)
    - vertices: list of (x,y,z)
    - normals: list of (nx,ny,nz) (may be empty)
    - faces: list of lists of (vi, ni) 1-based indices; vt ignored
    """
    verts = [(0.0, 0.0, 0.0)]  # pad to make it 1-based
    norms = [(0.0, 0.0, 1.0)]
    faces = []
    with open(path, 'r') as fh:
        for line in fh:
            if not line or line.startswith('#'):
                continue
            parts = line.strip().split()
            if not parts:
                continue
            tag = parts[0]
            if tag == 'v' and len(parts) >= 4:
                verts.append((float(parts[1]), float(parts[2]), float(parts[3])))
            elif tag == 'vn' and len(parts) >= 4:
                norms.append((float(parts[1]), float(parts[2]), float(parts[3])))
            elif tag == 'f' and len(parts) >= 4:
                poly = []
                for tok in parts[1:]:
                    # Supported face tokens: v, v//vn, v/vt, v/vt/vn
                    v_i, vt_i, vn_i = None, None, None
                    sub = tok.split('/')
                    if len(sub) == 1:
                        v_i = int(sub[0])
                    elif len(sub) == 2:
                        v_i = int(sub[0])
                        # ignore vt
                    else:
                        v_i = int(sub[0]) if sub[0] else None
                        vn_i = int(sub[2]) if sub[2] else None
                    poly.append((v_i, vn_i))
                faces.append(poly)
    return verts, norms, faces


def _faces_to_triangles(verts, norms, faces):
    """Convert OBJ faces list to triangles with per-vertex normals.
    Returns list of ((v1, n1), (v2, n2), (v3, n3)) where vX and nX are 3-tuples.
    If normals are missing, compute face normal and reuse for all vertices.
    """
    tris = []
    for face in faces:
        # face: list of (vi, ni)
        # Triangulate by fan over the list indices, not the vertex ids
        if len(face) < 3:
            continue
        for k in range(1, len(face) - 1):
            (i0, n0_idx) = face[0]
            (i1, n1_idx) = face[k]
            (i2, n2_idx) = face[k + 1]
            v0, v1, v2 = verts[i0], verts[i1], verts[i2]

            if n0_idx and n1_idx and n2_idx and len(norms) > max(n0_idx, n1_idx, n2_idx):
                n0, n1, n2 = norms[n0_idx], norms[n1_idx], norms[n2_idx]
            else:
                n = _compute_face_normal(v0, v1, v2)
                n0 = n1 = n2 = n
            tris.append(((v0, n0), (v1, n1), (v2, n2)))
    return tris


def _triangles_to_cgo(triangles, color_tuple):
    obj = [BEGIN, TRIANGLES, COLOR, color_tuple[0], color_tuple[1], color_tuple[2]]
    for ((v0, n0), (v1, n1), (v2, n2)) in triangles:
        obj.extend([NORMAL, n0[0], n0[1], n0[2], VERTEX, v0[0], v0[1], v0[2]])
        obj.extend([NORMAL, n1[0], n1[1], n1[2], VERTEX, v1[0], v1[1], v1[2]])
        obj.extend([NORMAL, n2[0], n2[1], n2[2], VERTEX, v2[0], v2[1], v2[2]])
    obj.append(END)
    return obj


def _strip_quotes(s):
    if not isinstance(s, str):
        return s
    s = s.strip()
    if (s.startswith("'") and s.endswith("'")) or (s.startswith('"') and s.endswith('"')):
        return s[1:-1]
    return s


def _center_of(objname):
    try:
        ext = cmd.get_extent(objname)
        if not ext:
            return None
        c = [(ext[0][i] + ext[1][i]) * 0.5 for i in range(3)]
        return c
    except Exception:
        return None


def _fmt_vec(v):
    if v is None:
        return 'None'
    return '[%.3f, %.3f, %.3f]' % (v[0], v[1], v[2])


def _resolve_color(color):
    """Return an (r,g,b) tuple for various color inputs.
    Accepts:
      - PyMOL color name (string)
      - 'grayNN'/'greyNN' names (auto-define if needed)
      - tuple/list of 3 floats
    Falls back to (0.9, 0.9, 0.9) with warnings.
    """
    # List/tuple directly
    if isinstance(color, (list, tuple)) and len(color) == 3:
        try:
            return (float(color[0]), float(color[1]), float(color[2]))
        except Exception:
            print(f"[fastblob] WARN: invalid numeric color {color}; falling back to white")
            return (0.9, 0.9, 0.9)

    # String: strip quotes and try PyMOL lookup
    if isinstance(color, str):
        name = _strip_quotes(color)
        try:
            tup = cmd.get_color_tuple(name)
        except Exception:
            tup = None
        if tup:
            return tup
        # Try gray/greyNN explicit
        m = re.match(r"^(gr[ae]y)(\d{1,3})$", name, re.IGNORECASE)
        if m:
            val = max(0, min(100, int(m.group(2)))) / 100.0
            cname = f"auto_{name.lower()}"
            try:
                cmd.set_color(cname, [val, val, val])
                tup = cmd.get_color_tuple(cname)
                if tup:
                    print(f"[fastblob] INFO: defined color '{cname}' => {tup}")
                    return tup
            except Exception as e:
                print(f"[fastblob] WARN: set_color failed for '{cname}': {e}")
        print(f"[fastblob] WARN: unknown color '{color}'; using (0.9,0.9,0.9)")
        return (0.9, 0.9, 0.9)

    print(f"[fastblob] WARN: unsupported color type {type(color)}; using (0.9,0.9,0.9)")
    return (0.9, 0.9, 0.9)


def blob_to_cgo(obj, resolution=8, level=1.0, buffer=10.0, color='gray90', name=None, delete_intermediate=True):
    """Create a single isosurface for selection/object `obj`, convert it to CGO, and return the CGO object name.
    Includes verbose prints for debugging in the PyMOL log.
    """
    print(f"[fastblob] blob_to_cgo start: obj={obj}, res={resolution}, level={level}, buffer={buffer}, color={color}, name={name}")
    cmd.set('gaussian_b_floor', 50)
    cmd.set('gaussian_resolution', float(resolution))
    mapname = f"map.{obj}"
    surfname = f"surf.{obj}"
    cmd.map_new(mapname, 'gaussian', grid=1, selection=obj, buffer=float(buffer))
    print(f"[fastblob] map_new done: {mapname}")
    cmd.isosurface(surfname, mapname, float(level))
    print(f"[fastblob] isosurface done: {surfname}")
    src_center = _center_of(obj)
    surf_center = _center_of(surfname)
    print(f"[fastblob] centers: src {obj} -> {_fmt_vec(src_center)} ; surf {surfname} -> {_fmt_vec(surf_center)}")

    # Attempt OBJ export and parse
    tmpdir = tempfile.gettempdir()
    obj_path = os.path.join(tmpdir, f"{surfname}.obj")
    print(f"[fastblob] saving surface as OBJ: {obj_path}")
    # Restrict export to only the surface to avoid exporting other visible geometry
    enabled_before = []
    try:
        try:
            enabled_before = cmd.get_names('objects', 1)
        except Exception:
            enabled_before = []
        cmd.disable('all')
        cmd.enable(surfname)
        cmd.save(obj_path, surfname)
    except Exception as e:
        print(f"[fastblob] ERROR: save OBJ failed for {surfname}: {e}")
        raise
    finally:
        try:
            cmd.disable(surfname)
            for n in enabled_before:
                cmd.enable(n)
        except Exception as e2:
            print(f"[fastblob] WARN: failed to restore enable states: {e2}")

    verts, norms, faces = _parse_obj(obj_path)
    print(f"[fastblob] OBJ parsed: verts={len(verts)-1}, norms={len(norms)-1}, faces={len(faces)}")
    tris = _faces_to_triangles(verts, norms, faces)
    print(f"[fastblob] Triangles generated: n_tris={len(tris)}")

    # Apply surface object's transform: OBJ may be in local object coordinates
    try:
        M_surf = cmd.get_object_matrix(surfname)
        if M_surf:
            R_surf, t_surf = _decode_rt(M_surf)
            print(f"[fastblob] surface matrix: R={R_surf} t={t_surf}")
            tris = _apply_rt_to_triangles(tris, R_surf, t_surf)
        else:
            print("[fastblob] NOTE: surface matrix empty; assuming world coords in OBJ")
    except Exception as e:
        print(f"[fastblob] WARN: could not get/apply surface matrix: {e}")

    color_tuple = _resolve_color(color)
    print(f"[fastblob] color tuple: {color_tuple}")
    cgo_data = _triangles_to_cgo(tris, color_tuple)

    cgo_name = name or cmd.get_unused_name(f"cgo_{obj}")
    cmd.load_cgo(cgo_data, cgo_name)
    cgo_center = _center_of(cgo_name)
    print(f"[fastblob] CGO loaded: {cgo_name} ; center -> {_fmt_vec(cgo_center)}")

    # If the CGO center doesn't match the surface center, translate the CGO and adjust cached tris
    delta = None
    if surf_center and cgo_center:
        delta = [surf_center[i] - cgo_center[i] for i in range(3)]
        if any(abs(d) > 1e-3 for d in delta):
            try:
                cmd.translate(delta, object=cgo_name, camera=0)
                cgo_center2 = _center_of(cgo_name)
                print(f"[fastblob] adjusted CGO '{cgo_name}' by delta {_fmt_vec(delta)} ; new center -> {_fmt_vec(cgo_center2)}")
            except Exception as e:
                print(f"[fastblob] WARN: could not translate CGO to match surface center: {e}")

    # Cache only the master triangles to enable baked replication (avoid per-replica caches)
    try:
        tris_world = tris
        if delta and any(abs(d) > 1e-3 for d in delta):
            R_ident = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
            tris_world = _apply_rt_to_triangles(tris, R_ident, delta)
        _MASTER_TRI_CACHE[cgo_name] = {"tris": tris_world, "color": color_tuple}
        print(f"[fastblob] cached master triangles for {cgo_name}: n_tris={len(tris_world)}")
    except Exception as e:
        print(f"[fastblob] WARN: caching master triangles failed: {e}")

    if delete_intermediate:
        try:
            cmd.delete(surfname)
            cmd.delete(mapname)
        except Exception as e:
            print(f"[fastblob] WARN: delete intermediate failed: {e}")
        try:
            if os.path.exists(obj_path):
                os.remove(obj_path)
        except Exception as e:
            print(f"[fastblob] WARN: remove temp OBJ failed: {e}")

    return cgo_name


def _decode_rt(m):
    """Decode PyMOL 4x4 transform (row-major) into (R, t).
    Assumes layout:
      [ R00 R01 R02 0,
        R10 R11 R12 0,
        R20 R21 R22 0,
        t0  t1  t2  1 ]
    """
    R = [
        [m[0], m[1], m[2]],
        [m[4], m[5], m[6]],
        [m[8], m[9], m[10]],
    ]
    t = [m[12], m[13], m[14]]
    return R, t


def _encode_rt(R, t):
    """Encode (R, t) into PyMOL row-major 4x4."""
    return [
        R[0][0], R[0][1], R[0][2], 0.0,
        R[1][0], R[1][1], R[1][2], 0.0,
        R[2][0], R[2][1], R[2][2], 0.0,
        t[0],     t[1],     t[2],   1.0,
    ]


def _apply_rt_to_triangles(triangles, R, t):
    """Apply rotation R (3x3) and translation t (3,) to triangle vertices and normals."""
    def mulR(v):
        return [
            R[0][0]*v[0] + R[0][1]*v[1] + R[0][2]*v[2],
            R[1][0]*v[0] + R[1][1]*v[1] + R[1][2]*v[2],
            R[2][0]*v[0] + R[2][1]*v[1] + R[2][2]*v[2],
        ]
    out = []
    for ((v0, n0), (v1, n1), (v2, n2)) in triangles:
        tv0 = mulR(v0); tv1 = mulR(v1); tv2 = mulR(v2)
        tv0 = [tv0[0]+t[0], tv0[1]+t[1], tv0[2]+t[2]]
        tv1 = [tv1[0]+t[0], tv1[1]+t[1], tv1[2]+t[2]]
        tv2 = [tv2[0]+t[0], tv2[1]+t[1], tv2[2]+t[2]]
        tn0 = mulR(n0); tn1 = mulR(n1); tn2 = mulR(n2)
        out.append(((tv0, tn0), (tv1, tn1), (tv2, tn2)))
    return out


def _mat3_mul(A, B):
    return [
        [A[0][0]*B[0][0] + A[0][1]*B[1][0] + A[0][2]*B[2][0],
         A[0][0]*B[0][1] + A[0][1]*B[1][1] + A[0][2]*B[2][1],
         A[0][0]*B[0][2] + A[0][1]*B[1][2] + A[0][2]*B[2][2]],
        [A[1][0]*B[0][0] + A[1][1]*B[1][0] + A[1][2]*B[2][0],
         A[1][0]*B[0][1] + A[1][1]*B[1][1] + A[1][2]*B[2][1],
         A[1][0]*B[0][2] + A[1][1]*B[1][2] + A[1][2]*B[2][2]],
        [A[2][0]*B[0][0] + A[2][1]*B[1][0] + A[2][2]*B[2][0],
         A[2][0]*B[0][1] + A[2][1]*B[1][1] + A[2][2]*B[2][1],
         A[2][0]*B[0][2] + A[2][1]*B[1][2] + A[2][2]*B[2][2]],
    ]


def _mat3_transpose(R):
    return [
        [R[0][0], R[1][0], R[2][0]],
        [R[0][1], R[1][1], R[2][1]],
        [R[0][2], R[1][2], R[2][2]],
    ]


def _mat3_vec_mul(R, v):
    return [
        R[0][0]*v[0] + R[0][1]*v[1] + R[0][2]*v[2],
        R[1][0]*v[0] + R[1][1]*v[1] + R[1][2]*v[2],
        R[2][0]*v[0] + R[2][1]*v[1] + R[2][2]*v[2],
    ]


def _compose_rt(A_R, A_t, B_R, B_t):
    """Compose transforms A and B: result maps by A then B if used as M = B * A
    Here we want M = A * B (apply B then A), so use accordingly where called.
    Returns (R, t) with t = A_R * B_t + A_t
    """
    R = _mat3_mul(A_R, B_R)
    t = _mat3_vec_mul(A_R, B_t)
    t = [t[0] + A_t[0], t[1] + A_t[1], t[2] + A_t[2]]
    return R, t


def _mat4_inv_rigid(m):
    R, t = _decode_rt(m)
    Rinv = _mat3_transpose(R)
    tneg = _mat3_vec_mul(Rinv, [-t[0], -t[1], -t[2]])
    return _encode_rt(Rinv, tneg)


def replicate_cgo_to_symmetry(cgo_name, source_object, targets_prefix=None, targets=None, group_name=None):
    """Replicate a CGO by applying symmetry object matrices.
    - cgo_name: CGO object to copy
    - source_object: the original object on which the CGO was based
    - targets_prefix: if provided, replicate to all objects whose name startswith this prefix
    - targets: explicit list of target object names (overrides prefix)
    - group_name: if provided, group all replicated CGOs
    Returns list of created CGO object names.
    """
    print(f"[fastblob] replicate_cgo_to_symmetry start: cgo={cgo_name}, source={source_object}, prefix={targets_prefix}, targets={targets}")
    if targets is None:
        all_objs = cmd.get_names('objects')
        if targets_prefix:
            targets_prefix = _strip_quotes(targets_prefix)
            targets = [n for n in all_objs if n.startswith(targets_prefix)]
        else:
            # heuristic: all objects starting with source_object and not equal to it
            targets = [n for n in all_objs if n != source_object and n.startswith(f"{source_object}")]
    print(f"[fastblob] targets resolved: {targets}")
    print(f"[fastblob] center src {source_object} -> {_fmt_vec(_center_of(source_object))}")
    print(f"[fastblob] center master CGO {cgo_name} -> {_fmt_vec(_center_of(cgo_name))}")
    if not targets:
        print("[fastblob] No targets found; nothing to replicate.")
        return []

    try:
        M_src = cmd.get_object_matrix(source_object)
        if not M_src:
            print("[fastblob] Source matrix empty; using identity.")
            M_src = [1.0, 0.0, 0.0, 0.0,
                     0.0, 1.0, 0.0, 0.0,
                     0.0, 0.0, 1.0, 0.0,
                     0.0, 0.0, 0.0, 1.0]
    except Exception as e:
        print(f"[fastblob] WARN: get_object_matrix failed for source '{source_object}': {e}; using identity.")
        M_src = [1.0, 0.0, 0.0, 0.0,
                 0.0, 1.0, 0.0, 0.0,
                 0.0, 0.0, 1.0, 0.0,
                 0.0, 0.0, 0.0, 1.0]

    M_src_inv = _mat4_inv_rigid(M_src)
    created = []
    for tgt in targets:
        try:
            M_tgt = cmd.get_object_matrix(tgt)
            if not M_tgt:
                print(f"[fastblob] WARN: target '{tgt}' matrix empty; skipping.")
                continue
            # Compute delta = M_tgt * inv(M_src) using (R,t) composition
            R_src, t_src = _decode_rt(M_src)
            R_src_inv = _mat3_transpose(R_src)
            t_src_inv = _mat3_vec_mul(R_src_inv, [-t_src[0], -t_src[1], -t_src[2]])

            R_tgt, t_tgt = _decode_rt(M_tgt)
            R_delta, t_delta = _compose_rt(R_tgt, t_tgt, R_src_inv, t_src_inv)
            M_delta = _encode_rt(R_delta, t_delta)
            print(f"[fastblob] DEBUG: tgt={tgt} t_src={t_src} t_tgt={t_tgt} t_delta={t_delta}")
            dup = cmd.get_unused_name(f"{cgo_name}_{tgt}")
            cmd.copy(dup, cgo_name)
            cmd.transform_object(dup, M_delta)
            print(f"[fastblob] center replicated CGO {dup} -> {_fmt_vec(_center_of(dup))}")
            created.append(dup)
            print(f"[fastblob] replicated to '{dup}' using delta transform.")
        except Exception as e:
            print(f"[fastblob] ERROR: replicate to '{tgt}' failed: {e}")

    if group_name and created:
        try:
            cmd.group(group_name, ' '.join(created))
            print(f"[fastblob] grouped {len(created)} objects into '{group_name}'.")
        except Exception as e:
            print(f"[fastblob] WARN: grouping failed: {e}")

    return created


def fast_blob_symmetry(obj, resolution=8, level=1.0, buffer=10.0, color='gray90', targets_prefix=None, group_name=None):
    """High-level helper: build one blob CGO for `obj` and replicate to symmetry copies.
    - targets_prefix: limit replication to objects starting with this prefix (e.g., copies made by supercell)
    - group_name: group for all created CGOs
    Returns (cgo_master, replicated_list)
    """
    print(f"[fastblob] fast_blob_symmetry: obj={obj}, res={resolution}, level={level}, buffer={buffer}, color={color}, prefix={targets_prefix}")
    cgo_master = blob_to_cgo(obj, resolution=resolution, level=level, buffer=buffer, color=color, name=None, delete_intermediate=True)
    if targets_prefix:
        # Prefer replicating via supercell logic (coordinates-based), since supercell writes coordinates not object matrices
        replicated = replicate_cgo_to_supercell_targets(cgo_master, source_object=obj, targets_prefix=targets_prefix, group_name=group_name)
    else:
        replicated = replicate_cgo_to_symmetry(cgo_master, source_object=obj, targets_prefix=targets_prefix, targets=None, group_name=group_name)
    print(f"[fastblob] fast_blob_symmetry done: master={cgo_master}, replicated={len(replicated)}")
    return cgo_master, replicated


# Expose commands inside PyMOL
cmd.extend('blob_to_cgo', blob_to_cgo)
cmd.extend('replicate_cgo_to_symmetry', replicate_cgo_to_symmetry)
cmd.extend('fast_blob_symmetry', fast_blob_symmetry)


def duplicate_cgo_translate(cgo_name, dx=50.0, dy=0.0, dz=0.0, name=None):
    """Duplicate a CGO object and translate the copy by (dx,dy,dz) in object space.
    Returns the new object name. Prints debug info.
    """
    print(f"[fastblob] duplicate_cgo_translate: src={cgo_name}, d=({dx},{dy},{dz}), name={name}")
    dup = name or cmd.get_unused_name(f"{cgo_name}_offset")
    cmd.copy(dup, cgo_name)
    try:
        # Prefer simple translate for clarity
        cmd.translate([float(dx), float(dy), float(dz)], object=dup, camera=0)
        print(f"[fastblob] translated '{dup}' by ({dx},{dy},{dz})")
    except Exception as e:
        print(f"[fastblob] WARN: translate failed ({e}); attempting transform_object")
        R = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        t = [float(dx), float(dy), float(dz)]
        M = _encode_rt(R, t)
        cmd.transform_object(dup, M)
        print(f"[fastblob] transformed '{dup}' with explicit matrix.")
    return dup


def simple_blob_offset(obj, dx=50.0, resolution=8, level=1.0, buffer=10.0, color='gray90'):
    """Debug helper: create a blob CGO for `obj`, then duplicate and translate by dx.
    Returns (master_cgo, offset_cgo).
    """
    print(f"[fastblob] simple_blob_offset: obj={obj}, dx={dx}")
    master = blob_to_cgo(obj, resolution=resolution, level=level, buffer=buffer, color=color)
    offset = duplicate_cgo_translate(master, dx=dx, dy=0.0, dz=0.0)
    print(f"[fastblob] simple_blob_offset done: {master}, {offset}")
    return master, offset


cmd.extend('duplicate_cgo_translate', duplicate_cgo_translate)
cmd.extend('simple_blob_offset', simple_blob_offset)


def replicate_cgo_to_supercell_targets(cgo_name, source_object, targets_prefix='m', group_name=None):
    """Replicate CGO to existing supercell-generated targets by computing the same
    symmetry transforms used by supercell_2012.symexpcell.

    The function scans objects whose names start with `targets_prefix` and match
    either mabc_idx or mA_B_C_idx, extracts cell shift (a,b,c) and symmetry index (idx),
    builds the corresponding transform matrix, and applies it to a copy of `cgo_name`.

    Returns list of created CGO object names.
    """
    print(f"[fastblob] replicate_cgo_to_supercell_targets: cgo={cgo_name}, source={source_object}, prefix={targets_prefix}")
    from pymol import xray
    try:
        import numpy as np
    except Exception as e:
        print(f"[fastblob] ERROR: numpy required for supercell replication: {e}")
        return []

    all_objs = cmd.get_names('objects')
    cand = [n for n in all_objs if n.startswith(_strip_quotes(targets_prefix))]
    if not cand:
        print("[fastblob] No matching supercell targets found.")
        return []

    # Print centers of interest up-front
    print(f"[fastblob] center src {source_object} -> {_fmt_vec(_center_of(source_object))}")
    print(f"[fastblob] center master CGO {cgo_name} -> {_fmt_vec(_center_of(cgo_name))}")
    for n in cand:
        print(f"[fastblob] center target {n} -> {_fmt_vec(_center_of(n))}")

    sym = cmd.get_symmetry(source_object)
    cell_edges = list(sym[0:3])
    cell_angles = list(sym[3:6])
    spacegroup = sym[6]

    # Build basis (as in cellbasis)
    from math import cos, sin, radians, sqrt
    rad = [radians(i) for i in cell_angles]
    basis = np.identity(4)
    basis[0][1] = cos(rad[2])
    basis[1][1] = sin(rad[2])
    basis[0][2] = cos(rad[1])
    basis[1][2] = (cos(rad[0]) - basis[0][1]*basis[0][2]) / basis[1][1]
    basis[2][2] = sqrt(1 - basis[0][2]**2 - basis[1][2]**2)
    edges_vec = np.array(cell_edges + [1.0])
    basis = basis * edges_vec
    basis = np.matrix(basis)

    extent = cmd.get_extent(source_object)
    center = (np.array(extent[0]) + np.array(extent[1])) * 0.5
    center = np.matrix(center.tolist() + [1.0]).T
    basis_inv = basis.I
    center_cell = basis_inv * center

    spacegroup = xray.space_group_map.get(spacegroup, spacegroup)
    matrices = xray.sg_sym_to_mat_list(spacegroup)

    created = []
    for tgt in cand:
        # Parse names: m000_12 or m0_0_0_12 forms
        a = b = c = None
        idx = None
        m = re.match(r"^([A-Za-z]+)(\d)(\d)(\d)_(\d+)$", tgt)
        if m:
            a, b, c, idx = int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5))
        else:
            m2 = re.match(r"^([A-Za-z]+)(\d+)_(\d+)_(\d+)_(\d+)$", tgt)
            if m2:
                a, b, c, idx = int(m2.group(2)), int(m2.group(3)), int(m2.group(4)), int(m2.group(5))
            else:
                # Try any prefix; extract trailing idx after underscore
                m3 = re.match(r"^.*?(\d+)_(\d+)$", tgt)
                if m3:
                    a, b, c, idx = 0, 0, 0, int(m3.group(2))
        if idx is None or idx < 1 or idx > len(matrices):
            print(f"[fastblob] WARN: cannot parse supercell target '{tgt}', skipping")
            continue

        mat = np.matrix(matrices[idx - 1])
        shift = np.floor(mat * center_cell)
        mat[0:3, 3] -= shift[0:3, 0]
        # add extra cell shift
        extra_shift = np.array([[float(a)], [float(b)], [float(c)]])
        mat[0:3, 3] += extra_shift

        mat_cart = basis * mat * basis_inv
        cache_entry = _MASTER_TRI_CACHE.get(cgo_name)

        # Debug: check predicted transformed center vs actual target center
        extent_tgt = cmd.get_extent(tgt)
        center_tgt = ((np.array(extent_tgt[0]) + np.array(extent_tgt[1])) * 0.5) if extent_tgt else None
        pred = (mat_cart * center).A1[:3]
        print(f"[fastblob] DEBUG center: src->{np.array(center.T).ravel().tolist()[:3]} pred->{pred.tolist()} tgt->{center_tgt.tolist() if center_tgt is not None else None}")

        if cache_entry is not None:
            # Bake transform into geometry for precise positioning
            tris0 = cache_entry["tris"]
            color_tuple = cache_entry["color"]
            R = [
                [float(mat_cart[0,0]), float(mat_cart[0,1]), float(mat_cart[0,2])],
                [float(mat_cart[1,0]), float(mat_cart[1,1]), float(mat_cart[1,2])],
                [float(mat_cart[2,0]), float(mat_cart[2,1]), float(mat_cart[2,2])],
            ]
            t = [float(mat_cart[0,3]), float(mat_cart[1,3]), float(mat_cart[2,3])]
            tris_t = _apply_rt_to_triangles(tris0, R, t)
            cgo_data = _triangles_to_cgo(tris_t, color_tuple)
            dup = cmd.get_unused_name(f"{cgo_name}_{tgt}")
            cmd.load_cgo(cgo_data, dup)
            print(f"[fastblob] (baked) center replicated CGO {dup} -> {_fmt_vec(_center_of(dup))}")
            created.append(dup)
            print(f"[fastblob] replicated (supercell) to '{dup}' using idx={idx}, shift=({a},{b},{c})")
        else:
            mat_list = list(np.array(mat_cart).reshape(-1))
            dup = cmd.get_unused_name(f"{cgo_name}_{tgt}")
            cmd.copy(dup, cgo_name)
            cmd.transform_object(dup, mat_list, 0)
            print(f"[fastblob] center replicated CGO {dup} -> {_fmt_vec(_center_of(dup))}")
            created.append(dup)
            print(f"[fastblob] replicated (supercell) to '{dup}' using idx={idx}, shift=({a},{b},{c})")

    if group_name and created:
        try:
            cmd.group(group_name, ' '.join(created))
            print(f"[fastblob] grouped {len(created)} objects into '{group_name}'.")
        except Exception as e:
            print(f"[fastblob] WARN: grouping failed: {e}")

    return created


cmd.extend('replicate_cgo_to_supercell_targets', replicate_cgo_to_supercell_targets)


def print_object_centers(prefix=None):
    """Print center of geometry for all objects, optionally filtered by prefix."""
    names = cmd.get_names('objects')
    if prefix:
        prefix = _strip_quotes(prefix)
        names = [n for n in names if n.startswith(prefix)]
    for n in names:
        print(f"[fastblob] center {n} -> {_fmt_vec(_center_of(n))}")


cmd.extend('print_object_centers', print_object_centers)
