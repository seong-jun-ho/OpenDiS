# -*- coding: utf-8 -*-
"""Write the nodal displacement of one odb frame out as plain text.

The coupling's own Output_nodes file turns out to hold undeformed coordinates,
so the displacement that Section 3.1 is about has to come from the odb.  This
pulls one frame's U field and writes

    x  y  z  ux  uy  uz

one line per node, with x y z the node's original position.  Everything is in
the deck's own units, which for the shear box means multiples of b.

    abaqus python dump_u_odb.py <odb> <out.txt> [frame]

frame defaults to -1 (the last one).  Run it from the directory holding the odb
or give a full path.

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

        u = frame.fieldOutputs['U']
        # label -> original coordinates, taken from the instance definition
        coord = {}
        for inst in odb.rootAssembly.instances.values():
            for n in inst.nodes:
                coord[(inst.name, n.label)] = n.coordinates

        fh = open(out_path, 'w')
        # the reader needs the frame's time to work out where the dislocation
        # stood, so it goes in the file rather than being guessed downstream
        fh.write('# frame_time %.8e  step %s  frame %d/%d\n'
                 % (frame.frameValue, step.name,
                    want % len(step.frames), len(step.frames)))
        n_written = 0
        for v in u.values:
            key = (v.instance.name if v.instance else
                   odb.rootAssembly.instances.keys()[0], v.nodeLabel)
            c = coord.get(key)
            if c is None:
                continue
            fh.write('%.8e %.8e %.8e %.8e %.8e %.8e\n'
                     % (c[0], c[1], c[2], v.data[0], v.data[1], v.data[2]))
            n_written += 1
        fh.close()
        sys.stderr.write('wrote %d nodes to %s\n' % (n_written, out_path))
    finally:
        odb.close()
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv))
