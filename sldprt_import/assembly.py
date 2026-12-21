# SPDX-License-Identifier: GPL-3.0-or-later
"""SolidWorks assemblies (.sldasm, 2015 and later), read without SolidWorks and without Blender.

The assembly file is the same container as a part (reader.sections). Two of its sections are enough to rebuild it:

- ``swXmlContents/COMPINSTANCETREE``: an XML tree. ``swFile`` (id, type PART or ASSEMBLY, path), ``swModel`` (id, name, file,
  configuration, bounding box) and, inside the model of each assembly, its ``swReference``s: the placed components (name,
  instance number, model, configuration, suppressed, hidden, ``swTransform``). The transform is 16 numbers, a 4×4 matrix
  for row vectors (rotation in the first three rows, translation in metres in the last one).
- ``Contents/DisplayLists``: the display mesh of every model used, once each, in the model's own frame. Each model's block
  begins with the path of its file (UTF-16, as written when the meshes were saved: it may be another computer's, or the
  name before a Pack and Go); its faces follow, as in a part (reader.faces_at), then the properties of its bodies: colour,
  material name, transparency. A part is matched to its block by path, file name, or corners (match).

Parts the assembly holds no mesh for (assemblies saved without them, or top assemblies that keep only their sub-assemblies'
graphics) are read from their own .sldprt, and components of a sub-assembly that the tree does not list from the
sub-assembly's own file, when found in the assembly's folder or below (same name, or renamed by Pack and Go). Coordinates are kept in the SolidWorks frame (Y up): the importer turns the whole assembly once."""
import os
import re
import struct
import xml.etree.ElementTree as ET

from . import reader
from .reader import FormatError

OLE = b'\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1'


class Model:
    """A part or sub-assembly in one configuration."""

    def __init__(self, mid, name, path, kind, config, box=None):
        self.id, self.name, self.path, self.kind, self.config = mid, name, path, kind, config
        self.box = box   # (low, high) corners written by SolidWorks, metres, or None
        self.refs = []   # placed components (assemblies only)


class Ref:
    """A placed component: its model, its instance name (« name-3 »), suppressed / hidden, its matrix (rows, column vectors)."""

    def __init__(self, name, number, model, config, suppressed, hidden, matrix):
        self.name, self.number, self.model, self.config = name, number, model, config
        self.suppressed, self.hidden, self.matrix = suppressed, hidden, matrix

    @property
    def label(self):
        return f"{self.name}-{self.number}" if self.number else self.name


def _local(tag):
    return tag.rsplit('}', 1)[-1]


def matrix(text):
    """swTransform (row vectors, translation in the last row) → 4×4 rows for column vectors (Blender's Matrix)."""
    v = [float(x) for x in text.split()]
    if len(v) != 16:
        raise FormatError(f"Component transform with {len(v)} numbers (16 expected)")
    t = [v[0:4], v[4:8], v[8:12], v[12:16]]
    return [[t[j][i] for j in range(4)] for i in range(4)]


def _key(path):
    """Comparable form of a file path written by SolidWorks (Windows separators, any case)."""
    return path.replace('/', '\\').lower()


def tree(xml):
    """(top assembly model id, {id: Model}) from the COMPINSTANCETREE XML."""
    try:
        root = ET.fromstring(xml)
    except ET.ParseError as e:
        raise FormatError(f"Component tree unreadable ({e})")
    files = {}
    for el in root.iter():
        if _local(el.tag) == 'swFile':
            files[el.get('id')] = (el.get('swPath') or '', (el.get('swDocType') or '').upper())
    models = {}
    for el in root.iter():
        if _local(el.tag) != 'swModel':
            continue
        path, kind = files.get(el.get('swFileRef'), ('', ''))
        try:
            b = [float(x) for x in (el.get('swBoundingBox') or '').split()]
        except ValueError:
            b = []
        m = Model(el.get('id'), el.get('swName') or '?', path, kind, el.get('swConfigurationName') or '',
                  (b[:3], b[3:]) if len(b) == 6 else None)
        for r in el:
            if _local(r.tag) != 'swReference':
                continue
            m.refs.append(Ref(r.get('swName') or '?', int(r.get('swReferenceNumber') or 0), r.get('swModelRef'),
                              r.get('swConfigurationName') or '', (r.get('swSuppressed') or '').upper() == 'YES',
                              (r.get('swHidden') or '').upper() == 'YES',
                              matrix(r.get('swTransform') or '1 0 0 0 0 1 0 0 0 0 1 0 0 0 0 1')))
        models[m.id] = m
    top = None
    for el in root.iter():   # the configuration in use names the assembly itself
        if _local(el.tag) == 'swConfiguration' and el.get('swModelRef') in models:
            if top is None or (el.get('swMostRecentConfiguration') or '').upper() == 'YES':
                top = el.get('swModelRef')
    if top is None:
        used = {r.model for m in models.values() for r in m.refs}
        top = next((m.id for m in models.values() if m.kind == 'ASSEMBLY' and m.id not in used), None)
    if top is None or top not in models:
        raise FormatError("No assembly in the component tree")
    return top, models


# body properties (uoBodyPropInfo_c): colour (R, G, B, 0), a second colour, two empty strings, the material name
# (UTF-16, length first), then ambient, diffuse, specular, shininess, transparency, emission (doubles)
_BODY = re.compile(rb'\xff\xff\xff\xff[\x00-\xff][\x80-\xff]([\x00-\xff]{3})\x00\x00\x00\x00\x00[\x00-\xff]{3}\x00'
                   rb'\xff\xfe\xff\x00\xff\xfe\xff([\x00-\xfe])', re.S)
_EXT = re.compile(b'|'.join(re.escape(e.encode('utf-16-le')) for e in ('.SLDPRT', '.sldprt', '.SldPrt', '.SLDASM', '.sldasm', '.SldAsm')))


def _paths(dl):
    """[(offset, path)] of the file paths in the display lists: MFC strings (ff fe ff, length in characters, UTF-16) ending
    in .sldprt or .sldasm, in any language."""
    out = []
    for m in _EXT.finditer(dl):
        end = m.end()
        k = dl.rfind(b'\xff\xfe\xff', max(0, m.start() - 1100), m.start())
        if k < 0:
            continue
        n, q = dl[k + 3], k + 4
        if n == 0xff:   # 255 characters or more: 2-byte length
            n, q = struct.unpack_from('<H', dl, k + 4)[0], k + 6
        if q + 2 * n != end:
            continue
        try:
            out.append((k, dl[q:end].decode('utf-16-le')))
        except UnicodeDecodeError:
            continue
    return out


class Block:
    """The display mesh of one part in the display lists: the path written with it, its faces, its corners, where it ends."""

    def __init__(self, path, faces, start, end):
        self.path, self.faces, self.start, self.end = path, faces, start, end
        lo, hi = [float('inf')] * 3, [float('-inf')] * 3
        for _o, v, _n, _l in faces:
            for c in range(3):
                xs = v[c::3]
                lo[c], hi[c] = min(lo[c], min(xs)), max(hi[c], max(xs))
        self.box = (lo, hi)


def blocks(dl):
    """[Block] of the parts, in the order of the file: each one runs from the path of its file to the next path."""
    marks = []
    for k, path in _paths(dl):
        if not marks or _key(marks[-1][1]) != _key(path):
            marks.append((k, path))
    F = reader.faces_at(dl)
    out = []
    for i, (start, path) in enumerate(marks):
        end = marks[i + 1][0] if i + 1 < len(marks) else len(dl)
        got = [f for f in F if start <= f[0] < end]
        if got and _key(path).endswith('.sldprt'):
            out.append(Block(path, got, start, end))
    return out


def colour(dl, start, end):
    """(r, g, b, alpha) from the body properties between start and end (the last one naming a material wins), or None."""
    best = None
    for m in _BODY.finditer(dl, start, end):
        r, g, b = m.group(1)
        n, q = m.group(2)[0], m.end()
        if q + 2 * n + 48 > len(dl):
            continue
        try:
            name = dl[q:q + 2 * n].decode('utf-16-le')
        except UnicodeDecodeError:
            continue
        d = struct.unpack_from('<6d', dl, q + 2 * n)
        if not all(0.0 <= x <= 1.0 for x in d):
            continue
        c = (r / 255, g / 255, b / 255, 1.0 - d[4])
        if name or best is None or not best[1]:
            best = (c, name)
    return best[0] if best else None


def _gap(a, b):
    """Largest difference between two boxes, relative to their size (0: the same)."""
    size = max(max(h - l for l, h in zip(*a)), 1e-6)
    return max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q)) / size


def _base(path):
    return _key(path).rsplit('\\', 1)[-1]


def _stem(path):
    b = _base(path)
    return b.rsplit('.', 1)[0] if '.' in b else b


def _renamed(a, b):
    """Two file stems of one part, one of them renamed by Pack and Go (a suffix added: « name_suffix »)."""
    return a == b or a.startswith(b + '_') or b.startswith(a + '_')


def match(blocks, models):
    """{model id: Block}. A part takes the block written with its path, else with its file name (the folder moved), else
    with its name before or after a Pack and Go (a suffix added), else the free block whose corners are its own (files renamed by Pack and Go, paths of another computer); between several
    blocks, the corners decide. No box and no name in common: nothing (no guess)."""
    out, used = {}, set()
    parts = [m for m in models.values() if m.kind == 'PART']
    for rule in (lambda m, b: _key(b.path) == _key(m.path), lambda m, b: _base(b.path) == _base(m.path),
                 lambda m, b: _renamed(_stem(b.path), _stem(m.path)), None):
        for m in parts:
            if m.id in out:
                continue
            if rule is None:   # by the corners alone: free blocks, close enough
                if m.box is None:
                    continue
                cands = [i for i, b in enumerate(blocks) if i not in used and _gap(b.box, m.box) < 0.01]
            else:
                cands = [i for i, b in enumerate(blocks) if rule(m, b)]
            if not cands:
                continue
            cands.sort(key=lambda i: (i in used, _gap(blocks[i].box, m.box) if m.box else 0))
            out[m.id] = blocks[cands[0]]
            used.add(cands[0])
    return out


class Assembly:
    """A read .sldasm: its models, the top one, the display meshes, and what could not be found."""

    def __init__(self, path, files=None, shared=None):
        self.path = path
        self._files = files                               # file index of the folder, shared by the assemblies of one import
        self._shared = {} if shared is None else shared   # abspath -> Assembly already read
        self._shared.setdefault(os.path.abspath(path), self)
        with open(path, 'rb') as f:
            data = f.read()
        if data[:8] == OLE:
            raise FormatError("File saved before 2015 (older format): not supported yet")
        secs = reader.sections(data)
        xml = secs.get('swXmlContents/COMPINSTANCETREE')
        if not xml:
            raise FormatError("No component tree in this file (not an assembly?)")
        self.top, self.models = tree(xml)
        dl = secs.get('Contents/DisplayLists') or b''
        self._dl, self._blocks = dl, (blocks(dl) if dl else [])
        found = match(self._blocks, self.models)
        self.meshes = {k: [f[1:] for f in b.faces] for k, b in found.items()}   # {model id: [(vertices, normals, strip lengths)]}
        self.colours = {}                                                       # {model id: (r, g, b, alpha)}
        for k, b in found.items():
            c = colour(dl, b.start, b.end)
            if c:
                self.colours[k] = c
        self.subs = {}     # model id of a sub-assembly with no components in this tree -> Assembly read from its own file
        self._parts = {}   # model id of a part with no mesh here -> (faces, colour, path) read from its own file, or None

    def _index(self):
        """{file name (lower case): [paths]} of the .sldprt and .sldasm files in the assembly's folder and below (4 levels)."""
        if self._files is None:
            self._files, root, seen = {}, os.path.dirname(os.path.abspath(self.path)), 0
            for here, dirs, names in os.walk(root):
                if here[len(root):].count(os.sep) >= 4:
                    dirs[:] = []
                for n in names:
                    if n.lower().endswith(('.sldprt', '.sldasm')):
                        self._files.setdefault(n.lower(), []).append(os.path.join(here, n))
                seen += len(names)
                if seen > 50000:   # a whole disk: stop looking
                    break
        return self._files

    def find(self, model):
        """Path of the file of a part or sub-assembly next to the assembly: the same name, else the name before or after a
        Pack and Go (the longest one in common wins); None if not found or ambiguous."""
        idx = self._index()
        name = _base(model.path)
        if name in idx:
            return idx[name][0]
        ext = name.rsplit('.', 1)[-1] if '.' in name else ''
        stem = _stem(model.path)
        cands = [(len(n), ps) for n, ps in idx.items() if n.endswith('.' + ext) and _renamed(n.rsplit('.', 1)[0], stem)]
        if not cands:
            return None
        cands.sort(reverse=True)
        if len(cands) > 1 and cands[0][0] == cands[1][0]:
            return None
        return cands[0][1][0]

    def part_file(self, model):
        """Path of a part's own .sldprt next to the assembly, or None."""
        path = self.find(model)
        return path if path and path.lower().endswith('.sldprt') and os.path.exists(path) else None

    def part(self, model):
        """(display faces, colour, file) of a part the assembly holds no mesh for: from its own .sldprt, else from another
        assembly of the folder that keeps one; None if not found."""
        if model.id in self._parts:
            return self._parts[model.id]
        got, path = None, self.find(model)
        if path:
            try:
                with open(path, 'rb') as f:
                    data = f.read()
                dl = reader.sections(data).get('Contents/DisplayLists') if data[:8] != OLE else None
            except OSError:
                dl = None
            F = reader.faces(dl) if dl else []
            if F:
                got = (F, colour(dl, 0, len(dl)), path)
        if got is None:   # virtual parts, files left behind: the meshes another assembly of the folder keeps for it
            for paths in self._index().values():
                for p in paths:
                    if not p.lower().endswith('.sldasm') or os.path.abspath(p) == os.path.abspath(self.path):
                        continue
                    other = self._other(p)
                    hit = match(other._blocks, {model.id: model}).get(model.id) if other else None
                    if hit:
                        got = ([f[1:] for f in hit.faces], colour(other._dl, hit.start, hit.end), p)
                        break
                if got:
                    break
        self._parts[model.id] = got
        return got

    def _other(self, path):
        """Another assembly of the folder (read once for the whole import), or None if unreadable."""
        key = os.path.abspath(path)
        if key not in self._shared:
            try:
                a = Assembly(path, self._files, self._shared)
            except (FormatError, OSError):
                a = None
            self._shared[key] = a
        return self._shared[key]

    def sub(self, model):
        """The assembly of a sub-assembly whose components are only in its own file, found next to this one (None if not)."""
        if model.id not in self.subs:
            path, found = self.find(model), None
            if path:
                found = self._other(path)
            self.subs[model.id] = found
        return self.subs[model.id]


def read(path):
    return Assembly(path)
