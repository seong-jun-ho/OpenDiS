"""@package docstring
Remesh_LengthBased: remesh by segment length

Coarsen segments shorter than minseg, refine segments longer than maxseg.
Matches the exadis rule of the same name, step for step, on a network with no
junctions.
"""

import numpy as np
from ..disnet import DisNet, DisNode


def _removable(G: DisNet, tag) -> bool:
    """_removable: whether coarsening may delete this node

    Mirrors exadis SerialDisNet::constrained_node: a node is left alone unless
    it has exactly two arms and is not pinned.
    """
    if not (G.out_degree(tag) == 2
            and G.nodes(tag).constraint != DisNode.Constraints.PINNED_NODE):
        return False
    # (12/23/2026, junho) a two-arm node whose Burgers vectors do not cancel is not a discretisation node but the
    # place where two different dislocations end (a surface node whose third arm the DDM cleanup dropped, e.g. in an
    # element deleted by damage); merging it into a neighbour moves the imbalance onto a free node (is_sane fails)
    b = np.zeros(3)
    for e in G.tags_to_nodes[tag].edges():
        b += e.attr.burg_vec_from(tag)
    return bool(np.max(np.abs(b)) <= 1e-8)


def _movable(G: DisNet, tag, merged_already) -> bool:
    """_movable: whether coarsening may delete this node or move it

    _removable, and additionally not already the survivor of a merge earlier in
    this same pass. ExaDiS' merge_nodes_position (core/exadis/src/network.cpp)
    does not delete the absorbed node or the segment joining the two: for that
    self-connection it only zeroes the segment's Burgers vector and leaves the
    connection in place, with the removal deferred to a later purge. The
    survivor therefore carries a dead zero-Burgers arm for the rest of the
    pass, so its arm count reads 3 rather than 2 and constrained_node() calls
    it constrained.

    SIDE EFFECT, reproduced here deliberately: that freezes the node for the
    remainder of the pass. A further merge on one of its segments keeps it
    exactly where it is instead of moving it to the new mid-point, and a
    segment whose BOTH endpoints have already been merged is not coarsened at
    all, since merge_nodes returns without doing anything when both nodes are
    constrained. Any check that skipped arms with a zero Burgers vector when
    counting a node's connections would remove the freezing.

    Measured on tests/full_runs/02_frank_read_src at step 266, coarsening the
    chain A-B-C where B has both arms below minseg: ExaDiS merges B into C at
    their mid-point and then absorbs A without moving that survivor, landing
    at midpoint(B,C), while an unfrozen mid-point rule lands at
    midpoint(A, midpoint(B,C)), 4.69 away.
    """
    return (_removable(G, tag) and tag not in merged_already)


def Remesh_LengthBased(G: DisNet, params, plast_acc=None,
                       vel=None) -> None:
    """Remesh_LengthBased: coarsen below minseg, refine above maxseg

    Two shapes, chosen by params.interleave_coarsen_refine.

    True (default), matching exadis: ONE pass over the segment snapshot, each
    segment bisected or merged according to its length at the moment it is
    reached. This is the shape of exadis' refine_coarsen
    (core/exadis/src/remesh.h), and it is what makes a segment lengthened by an
    earlier merge in the same pass get bisected, with no rule saying so.

    False, matching ParaDiS: coarsening over the whole snapshot, then
    refinement, as ParaDiS' RemeshRule_2 does with MeshCoarsen(home) then
    MeshRefine(home) (external/paradis/src/RemeshRule_2.c). Refinement then
    takes its candidates per refine_from_fresh_scan, which only applies here.

    The two references genuinely differ, so pydis has to pick one, and the pick
    is measurable. On tests/full_runs/02_frank_read_src, with exadis' iteration
    orders imported so that ordering is not a variable, interleaving tracks
    exadis to round-off for the whole run (~1e-07, node counts equal at every
    step, 24/24 nodes and 2.8483e-08 at step 300). Two passes part from it at
    step 269: exadis bisects a 48.24 long segment (maxseg 40) that coarsening
    had just lengthened, and no choice of refinement candidates reproduces
    that, because at step 268 exadis leaves an equivalent 42.12 one alone. The
    difference is the pass structure, not the refinement rule.

    Lengths and merge points are read live in both shapes, at the moment each
    segment is visited. Only the candidate list is fixed in advance.

    Both shapes above are coarsen_mode 0. coarsen_mode 1 is a different
    algorithm and takes its own path: refine every over-long segment, then
    coarsen node by node. See _coarsen_nodes.
    """
    if getattr(params, 'coarsen_area', False):
        _coarsen_area(G, params, vel, plast_acc=plast_acc)

    if getattr(params, 'coarsen_mode', 0) == 1:
        # recycle=True: this refinement runs before any coarsening, so the
        # tag pool holds only what earlier passes freed, which exadis reuses
        _refine(G, params, list(G.all_segments_tags()), recycle=True,
                plast_acc=plast_acc)
        _coarsen_nodes(G, params, plast_acc=plast_acc)
        return

    all_segments_list = list(G.all_segments_tags())
    if getattr(params, 'interleave_coarsen_refine', True):
        _interleave(G, params, all_segments_list, plast_acc=plast_acc)
        return
    _coarsen(G, params, all_segments_list, plast_acc=plast_acc)
    if getattr(params, 'refine_from_fresh_scan', False):
        all_segments_list = list(G.all_segments_tags())
    _refine(G, params, all_segments_list, plast_acc=plast_acc)


def _follow_merges(merged_into, tag):
    """_follow_merges: where a tag ended up after earlier merges in this pass

    merged_into maps a removed node's tag to the tag that absorbed it. A
    survivor can itself be absorbed later, so the chain is followed to its end.
    """
    seen = set()
    while tag in merged_into and tag not in seen:
        seen.add(tag)
        tag = merged_into[tag]
    return tag


def _live_segment(G: DisNet, merged_into, tag1, tag2):
    """_live_segment: the segment a snapshot entry now names, or None

    Follows both endpoints through the merges made so far in this pass and
    checks the segment still exists. Returns (tag1, tag2, r1, r2, length) with
    r2 taken as the image of tag2 nearest tag1, all read live.
    """
    tag1 = _follow_merges(merged_into, tag1)
    tag2 = _follow_merges(merged_into, tag2)
    if tag1 == tag2:
        return None
    if not (G.has_node(tag1) and G.has_node(tag2) and G.has_segment(tag1, tag2)):
        return None
    r1 = G.nodes(tag1).R.copy()
    r2 = G.cell.closest_image(Rref=r1, R=G.nodes(tag2).R.copy())
    return tag1, tag2, r1, r2, float(np.linalg.norm(r2 - r1))


def _coarsen_segment(G: DisNet, tag1, tag2, r1, r2,
                     merged_into, merged_already, plast_acc=None) -> None:
    """_coarsen_segment: merge one under-length segment's endpoints

    RULE CHANGE (LengthBased): the second endpoint is removed and the first
    moved to the mid-point, where before the first was removed and the second
    left in place. Matches exadis SerialDisNet::merge_nodes
    (core/exadis/src/network.cpp), which merges n2 into n1 at the mid-point.

    _movable rather than _removable, so that a node already merged once in this
    pass keeps its position instead of moving again; see _movable for the exadis
    behavior this reproduces and its side effect.
    """
    if _movable(G, tag2, merged_already):
        tag, survivor, R = tag2, tag1, (0.5*(r1+r2)
                                        if _movable(G, tag1, merged_already)
                                        else r1)
    elif _movable(G, tag1, merged_already):
        tag, survivor, R = tag1, tag2, r2
    else:
        return
    if G.out_degree(tag) != 2:
        return
    G.remove_two_arm_node(tag, survivor=survivor, position=R, plast_acc=plast_acc)
    merged_into[tag] = survivor
    merged_already.add(survivor)


def _refine_segment(G: DisNet, tag1, tag2, r1, r2, recycle=False,
                    plast_acc=None) -> None:
    """_refine_segment: bisect one over-length segment

    A segment between two pinned nodes is left alone.

    RULE CHANGE (LengthBased): recycle=False by default, so a node inserted
    here cannot take a tag freed by coarsening earlier in the same pass. exadis
    frees tags only in SerialDisNet::purge_network, once the whole pass is
    over, so a tag freed during a pass is not available within it.

    recycle=True is for a refinement pass that runs before any coarsening, as
    coarsen_mode 1's does. Nothing has been freed within the pass yet there, so
    the pool holds only tags freed by earlier passes, which exadis' split_seg
    does draw on. Refusing them would be wrong rather than conservative:
    measured on tests/unit_tests/test3_remesh_rule at steps 302 and 380, where
    exadis reused a tag and pydis took maxindex+1.
    """
    if (G.nodes(tag1).constraint == DisNode.Constraints.PINNED_NODE and
            G.nodes(tag2).constraint == DisNode.Constraints.PINNED_NODE):
        return
    G.insert_node_between(tag1, tag2, G.get_new_tag(recycle=recycle),
                          (r1 + r2)/2.0, plast_acc=plast_acc)
    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed after a bisection")


def _interleave(G: DisNet, params, all_segments_list, plast_acc=None) -> None:
    """_interleave: one pass, each segment refined or coarsened as it is reached

    exadis' loop shape, and the reason it matters. ExaDiS' refine_coarsen
    (core/exadis/src/remesh.h) is a single loop over segment indices that tests
    each segment's length at the moment it reaches it and either bisects or
    merges. So a segment that an earlier merge in the same pass lengthened is
    bisected when the cursor gets to it, with no rule saying so; and one
    lengthened by a later merge is not. Running coarsening and refinement as two
    separate passes cannot express either case, which is what
    tests/full_runs/02_frank_read_src showed: at step 268 exadis leaves a 42.12
    long segment (maxseg 40) that coarsening had just lengthened, and at step
    269 it bisects a 48.24 one, in otherwise identical circumstances.

    ParaDiS is two passes, MeshCoarsen(home) then MeshRefine(home)
    (external/paradis/src/RemeshRule_2.c), so this is where the two references
    part company and pydis has to pick one. See Remesh_LengthBased.
    """
    merged_into = {}
    merged_already = set()
    for tag1, tag2 in all_segments_list:
        live = _live_segment(G, merged_into, tag1, tag2)
        if live is None:
            continue
        tag1, tag2, r1, r2, length = live
        if length > params.maxseg:
            _refine_segment(G, tag1, tag2, r1, r2, plast_acc=plast_acc)
        elif length < params.minseg:
            _coarsen_segment(G, tag1, tag2, r1, r2, merged_into, merged_already,
                             plast_acc=plast_acc)
    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed after interleave")


def _coarsen_nodes(G: DisNet, params, plast_acc=None) -> None:
    """_coarsen_nodes: coarsen_mode 1, node-centric coarsening

    Walks 2-arm unconstrained nodes rather than segments. A node whose shorter
    arm is under minseg is merged into its NEARER neighbour, and that neighbour
    stays where it is. Mirrors the coarsen_mode == 1 block of exadis'
    refine_coarsen (core/exadis/src/remesh.h), which is also the shape of
    ParaDiS' MeshCoarsen (external/paradis/src/RemeshRule_2.c), and is exadis'
    python-side default.

    Three ways it differs from mode 0, all of them consequences of walking
    nodes instead of segments:

    - NOTHING MOVES. The survivor is placed at r0, its own position taken as
      the image nearest the node being removed, so mode 1 only ever deletes
      nodes. Mode 0 puts the survivor at the mid-point of the merged segment.
    - The test is on the node, so a node needs only ONE arm under minseg to go;
      mode 0 needs the one segment it is looking at to be under minseg.
    - Constrained means `constraint != UNCONSTRAINED`, which also excludes
      surface and corner nodes; mode 0's constrained_node only excludes pinned
      ones.

    Two exadis details reproduced deliberately:

    - `frozen` mirrors the dead-arm side effect documented in _movable. A
      survivor keeps a zeroed-Burgers arm to the node it absorbed until the
      end-of-pass purge, so its arm count reads 3 and the `conn[i].num != 2`
      test skips it for the rest of the pass.
    - exadis also skips a candidate whose neighbour has no connections left.
      That cannot arise here: pydis deletes an absorbed node outright, so it
      cannot still be someone's neighbour.

    Neighbour order does not matter, unlike elsewhere in this file: it only
    decides which of l0, l1 is which, and the choice is made on the lengths.
    Only an exact tie would depend on the order.
    """
    frozen = set()
    for tag in list(G.all_nodes_tags()):
        if not G.has_node(tag) or tag in frozen:
            continue
        if G.out_degree(tag) != 2:
            continue
        if G.nodes(tag).constraint != DisNode.Constraints.UNCONSTRAINED:
            continue

        ri = G.nodes(tag).R.copy()
        nbrs = list(G.neighbors_tags(tag))
        r = [G.cell.closest_image(Rref=ri, R=G.nodes(n).R.copy()) for n in nbrs]
        length = [float(np.linalg.norm(ri_n - ri)) for ri_n in r]
        if min(length) > params.minseg:
            continue

        near = 0 if length[0] < length[1] else 1
        survivor, R = nbrs[near], r[near]
        G.remove_two_arm_node(tag, survivor=survivor, position=R, plast_acc=plast_acc)
        frozen.add(survivor)

    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed after "
                         "node-centric coarsening")


def _coarsen(G: DisNet, params, all_segments_list, plast_acc=None) -> None:
    """_coarsen: merge the endpoints of segments shorter than minseg

    all_segments_list fixes *which* segments are candidates (the pre-pass
    snapshot Remesh_LengthBased captured), but each one's length and merge
    point are read live, at the moment that segment is visited, not from a
    frozen snapshot. Matches exadis SerialDisNet::refine_coarsen
    (core/exadis/src/remesh.h:64-137): its single loop re-reads
    network->nodes[n].pos fresh on every iteration, so when two coarsening
    segments share an endpoint, the one visited second sees the first
    merge's result. Collecting every candidate from a frozen snapshot and
    applying them afterward -- the previous approach here -- computes both
    merge points from pre-coarsen positions instead, which disagrees with
    exadis whenever that sharing happens. Confirmed as a real cross-code
    divergence in tests/full_runs/03_binary_junction: two segments on
    either side of the same node were both under minseg at once.
    """
    # RULE CHANGE, to match ParaDiS: a snapshot entry naming a node that an
    # earlier merge in this same pass removed is followed to the node that
    # absorbed it, instead of being skipped. ParaDiS' MeshCoarsen
    # (RemeshRule_2.c) walks node keys by index over the live array and
    # re-reads each node's neighbours, so a merge earlier in the pass never
    # stops a later one; ExaDiS' refine_coarsen does the same walking segments
    # by index, whose endpoints a merge rewires to the survivor. Only this
    # tag-keyed snapshot lost the entry, and the segment it named survives the
    # merge reconnected to the survivor and is often still under minseg, so a
    # coarsening cascade stopped partway. Measured consequence: a closed
    # four-node loop of perimeter ~60 with two arms under minseg collapsed
    # completely in ParaDiS and ExaDiS and was left as a three-node loop here.
    #
    # Old version:
    #   for tag1, tag2 in all_segments_list:
    #       if not (G.has_node(tag1) and G.has_node(tag2)
    #              and G.has_segment(tag1, tag2)):
    #           continue
    merged_into = {}
    merged_already = set()
    for tag1, tag2 in all_segments_list:
        live = _live_segment(G, merged_into, tag1, tag2)
        if live is None:
            continue
        tag1, tag2, r1, r2, length = live
        if length < params.minseg:
            _coarsen_segment(G, tag1, tag2, r1, r2, merged_into, merged_already,
                             plast_acc=plast_acc)

    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed 1")


def _refine(G: DisNet, params, all_segments_list, recycle=False,
            plast_acc=None) -> None:
    """_refine: bisect segments longer than maxseg

    all_segments_list is the pre-coarsen snapshot from Remesh_LengthBased,
    not a fresh scan; see that function's docstring for why. A segment from
    that snapshot may no longer exist (one of its endpoints could have been
    the node coarsening just removed) and is skipped rather than treated as
    an error: exadis's equivalent loop simply never revisits a segment
    coarsening has already consumed either.
    """
    for tag1, tag2 in all_segments_list:
        live = _live_segment(G, {}, tag1, tag2)
        if live is None:
            continue
        tag1, tag2, r1, r2, length = live
        if length > params.maxseg:
            _refine_segment(G, tag1, tag2, r1, r2, recycle=recycle,
                            plast_acc=plast_acc)

    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed 2")


def _coarsen_area(G: DisNet, params, vel, plast_acc=None) -> None:
    """_coarsen_area: ParaDiS' area clause, which exadis and pydis lack

    ParaDiS' MeshCoarsen (src/Remesh.cc:731) removes a 2-arm node on EITHER
    of two tests:

        (A) (area2 < areaMin2) && (darea2dt < 0.0)    flat AND shrinking
        (B) (r1 < minSeg) || (r2 < minSeg)            an arm too short

    pydis follows exadis, whose refine_coarsen (core/exadis/src/remesh.h) is
    length-only, so only (B) is implemented, in _coarsen / _coarsen_nodes.
    This adds (A) alone, as a pass of its own ahead of them, so the union of
    the two passes is ParaDiS' union and the length path is left untouched.
    Off unless params.coarsen_area is set, so every existing caller keeps the
    behaviour it has.

    Measured reason for having it: over eps 0-0.21 % of tests/cmp_frs with the
    self force off, ParaDiS removes 145 nodes and 144 of them satisfy (A)
    only -- (B) never fires alone -- while pydis removes 1.  The nodes a
    missing self force leaves behind are FLAT, not SHORT: their arms run
    40-62 b against a minseg of 25.

    What this reproduces, and what it does not:

    - areaMin is ParaDiS' own, Initialize.cc:567-572, which is TWO lines:
      MIN(2*rtol*maxseg, minseg^2*sqrt(3)/4).  With a minseg given the second
      wins, and it is the area of an equilateral triangle on minseg.
    - area2 is Heron squared, exactly as ParaDiS writes it, and areaMin2 is
      areaMin squared, so the test is area < areaMin.
    - darea2dt comes from the NODE VELOCITIES by the product rule, as
      Remesh.cc:692-722 does, not from a difference between steps.  The
      velocities arrive from state["nodevels"]; with none the pass is skipped
      rather than guessed at.
    - r3 > maxseg is refused first (Remesh.cc:683): coarsening must not leave
      an over-length segment.
    - the glide-plane guard is CONSERVATIVE here.  The deck runs
      enforceGlidePlanes = 1, and ParaDiS then refuses a node whose arms sit
      on different planes, with three fuzzy exceptions (Remesh.cc:558-667).
      Only the first -- planes within a few degrees -- and the rann one are
      implemented; the exception that remaps each arm to its closest precise
      plane is not.  So this removes a subset of what ParaDiS removes, never
      a superset.
    - the survivor is the FIRST neighbour and stays where it is, matching
      MergeNode(node, nbr1, newPos = nbr1's position) at Remesh.cc:918.
      ParaDiS falls back to the second neighbour when that merge fails; here
      a frozen first neighbour simply ends the attempt.

    (11/24/2026, junho)
    """
    if vel is None:
        return
    maxseg = params.maxseg
    minseg = params.minseg
    rtol = getattr(params, 'rtol', None)
    if minseg is None or maxseg is None:
        return
    area_min = minseg * minseg * np.sqrt(3.0) / 4.0
    if rtol is not None:
        area_min = min(2.0 * rtol * maxseg, area_min)
    rann = getattr(params, 'rann', 0.0) or 0.0

    frozen = set()
    removed = 0
    for tag in list(G.all_nodes_tags()):
        if not G.has_node(tag) or tag in frozen:
            continue
        if G.out_degree(tag) != 2:
            continue
        if G.nodes(tag).constraint != DisNode.Constraints.UNCONSTRAINED:
            continue
        nbrs = list(G.neighbors_tags(tag))
        if nbrs[0] in frozen or not _removable(G, tag):
            continue
        v0 = vel.get(tag)
        v1 = vel.get(nbrs[0])
        v2 = vel.get(nbrs[1])
        if v0 is None or v1 is None or v2 is None:
            continue

        r0 = G.nodes(tag).R.copy()
        p1 = G.cell.closest_image(Rref=r0, R=G.nodes(nbrs[0]).R.copy())
        p2 = G.cell.closest_image(Rref=r0, R=G.nodes(nbrs[1]).R.copy())
        vec1, vec2 = p1 - r0, p2 - r0
        vec3 = vec2 - vec1
        r1 = float(np.linalg.norm(vec1))
        r2 = float(np.linalg.norm(vec2))
        r3 = float(np.linalg.norm(vec3))
        if r3 > maxseg:                                   # Remesh.cc:683
            continue
        if not _planes_compatible(G, tag, nbrs, r1, r2, rann):
            continue

        s = 0.5 * (r1 + r2 + r3)
        area2 = s * (s - r1) * (s - r2) * (s - r3)
        if area2 >= area_min * area_min:
            continue

        d1, d2 = v1 - v0, v2 - v0
        d3 = d2 - d1
        delta = 1.0e-16
        dr1 = float(np.dot(vec1, d1)) / (r1 + delta)
        dr2 = float(np.dot(vec2, d2)) / (r2 + delta)
        dr3 = float(np.dot(vec3, d3)) / (r3 + delta)
        dsdt = 0.5 * (dr1 + dr2 + dr3)
        darea2dt = (dsdt * (s - r1) * (s - r2) * (s - r3)
                    + s * (dsdt - dr1) * (s - r2) * (s - r3)
                    + s * (s - r1) * (dsdt - dr2) * (s - r3)
                    + s * (s - r1) * (s - r2) * (dsdt - dr3))
        if darea2dt >= 0.0:
            continue

        G.remove_two_arm_node(tag, survivor=nbrs[0], position=p1,
                              plast_acc=plast_acc)
        frozen.add(nbrs[0])
        removed += 1

    if removed:
        print('    area-coarsen: removed %d' % removed)

    if not G.is_sane():
        raise ValueError("Remesh_LengthBased: sanity check failed after "
                         "area-based coarsening")


def _planes_compatible(G: DisNet, tag, nbrs, r1, r2, rann) -> bool:
    """_planes_compatible: may a node with these two arms be coarsened out

    ParaDiS with enforceGlidePlanes refuses to coarsen a node whose arms lie
    on different glide planes, because removing it would move line onto a
    plane it does not belong to (Remesh.cc:558-667).  Two of its fuzzy
    exceptions are kept: planes within a few degrees (|n1.n2| > 0.9555, its
    own constant), and an arm shorter than rann.

    A segment with no plane normal recorded is treated as compatible, which
    is what the rest of pydis assumes about such segments.
    """
    try:
        n1 = G.segments((tag, nbrs[0])).plane_normal
        n2 = G.segments((tag, nbrs[1])).plane_normal
    except Exception:
        return True
    if n1 is None or n2 is None:
        return True
    n1 = np.asarray(n1, float)
    n2 = np.asarray(n2, float)
    a, b = np.linalg.norm(n1), np.linalg.norm(n2)
    if a < 1.0e-12 or b < 1.0e-12:
        return True
    if abs(float(np.dot(n1, n2)) / (a * b)) > 0.9555:
        return True
    return (r1 < rann) or (r2 < rann)
