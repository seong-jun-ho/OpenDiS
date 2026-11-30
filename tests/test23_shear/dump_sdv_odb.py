# -*- coding: utf-8 -*-
"""Write element centroids and state variables of one odb frame as text.

The VUMAT accumulates the transformation strain it has painted into STATE
variables, so the deposit itself -- as opposed to the displacement it ends up
producing -- can be read straight out of the odb.  That separates a shortfall
in what was laid down from a shortfall in how the body responded.

Output, one line per element:

    x  y  z  SDV1 SDV2 ... SDVn

with x y z the element centroid in the deck's units.

    abaqus python dump_sdv_odb.py <odb> <out.txt> [frame]

frame defaults to -1.

    (11/27/2026, junho)
"""
import sys

from odbAccess import openOdb


def main(argv):
    if len(argv) < 3:
        sys.stderr.write(__doc__)
        return 2
    odb_path, out_path = argv[1], argv[2]
    want = int(argv[3]) if len(argv) > 3 else -1

    odb = openOdb(odb_path, readOnly=True)
    try:
        step = odb.steps[odb.steps.keys()[-1]]
        frame = step.frames[want]
        sys.stderr.write('step %s, frame %d of %d, time %g\n'
                         % (step.name, want % len(step.frames),
                            len(step.frames), frame.frameValue))

        inst = odb.rootAssembly.instances.values()[0]
        node_xyz = {}
        for n in inst.nodes:
            node_xyz[n.label] = n.coordinates
        centroid = {}
        for e in inst.elements:
            pts = [node_xyz[l] for l in e.connectivity if l in node_xyz]
            if not pts:
                continue
            n = float(len(pts))
            centroid[e.label] = (sum(p[0] for p in pts) / n,
                                 sum(p[1] for p in pts) / n,
                                 sum(p[2] for p in pts) / n)

        # the SDVs come back as separate fields, SDV1 .. SDVn
        names = sorted([k for k in frame.fieldOutputs.keys()
                        if k.startswith('SDV')],
                       key=lambda s: int(s[3:]))
        # the stress tensor comes as one field of six components, which the
        # same per-element lookup handles if its components are named out
        tensors = [k for k in ('S', 'LE') if k in frame.fieldOutputs]
        if not names:
            sys.stderr.write('no SDV fields in this odb\n')
            return 1
        sys.stderr.write('%d state variables: %s .. %s\n'
                         % (len(names), names[0], names[-1]))

        frame_extra = {}
        for t in tensors:
            f = frame.fieldOutputs[t]
            comp = list(f.componentLabels)
            names = names + comp
            for i, c in enumerate(comp):
                d = {}
                for v in f.values:
                    d[v.elementLabel] = v.data[i]
                frame_extra[c] = d

        cols = dict(frame_extra)
        for nm in [n for n in names if n.startswith('SDV')]:
            d = {}
            for v in frame.fieldOutputs[nm].values:
                d[v.elementLabel] = v.data
            cols[nm] = d

        fh = open(out_path, 'w')
        fh.write('# x y z ' + ' '.join(names) + '\n')
        n_written = 0
        for lab in sorted(centroid.keys()):
            if lab not in cols[names[0]]:
                continue
            c = centroid[lab]
            fh.write('%.6e %.6e %.6e ' % c)
            fh.write(' '.join('%.6e' % cols[nm].get(lab, 0.0)
                              for nm in names))
            fh.write('\n')
            n_written += 1
        fh.close()
        sys.stderr.write('wrote %d elements to %s\n' % (n_written, out_path))
    finally:
        odb.close()
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
