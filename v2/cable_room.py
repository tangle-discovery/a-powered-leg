"""Rooms that belong to the cables, agreed by hand and read by both sides: the loom keeps inside, the covers cut their foam round the room and never read the loom. So neither has to be built before the other.
mm, leg coordinates: (x0,x1), (y0,y1), (z0,z1); right side is y negative. A change here is agreed between loom and covers first."""
BESIDE_BATTERY=dict(right_trunk=((-3.4,6.0),(-43.0,-34.3),(422.9,429.8)),            # trunk to the knee node, the knee angle's four wires, the node's two feeds: .4 round what is drawn
    left_release=((-6.6,12.2),(34.2,47.6),(422.9,429.8)))                            # hand release: lever base, bracket, adjuster, wire
PAD_CUT=dict(left=[(-6.5,3.3,33.8,43.4,422.9,425.1),(3.,12.2,38.2,47.6,422.9,426.3),(-6.6,-1.,40.7,47.6,427.1,429.8),(-1.6,38.6,.8,422.9,429.8)],
    right=[(.99,-38.68,3.97,422.9,426.8),(-3.4,6.,-43.,-34.3,426.7,429.8)])      # what the foam beside the battery's top really leaves free inside those rooms (25 Dec): boxes x0,x1,y0,y1,z0,z1 and round holes x,y,radius,z0,z1. Left the adjuster's nut, its bracket, the lever's base and the wire; right the hose's upper end, over it its loose wires
TRUNK=[(-4.3,36.4,296.),(-4.2,36.6,300.),(-2.2,36.6,310.),(.9,36.1,320.),(1.4,36.5,330.),(1.3,37.,340.),(.9,37.5,350.),(.9,37.8,360.),(.9,37.9,370.),(.8,37.84,378.),(.84,38.,392.),(.96,38.52,404.),(.99,38.68,410.),(.99,38.68,423.1)]      # middle line (x, |y|, z) of the right trunk's hose, 7 thick, where the ducts' foam closes round it (24 Dec); above z 370 as the loom drew it on 25 Dec
TAPE=[(306.,322.7),(331.7,351.9),(360.8,381.8),(390.6,410.4),(419.,420.6)]      # there foam tape is wound round that hose, 3.42 to 4.15 from its middle line; between them its clips and linings close it (25 Dec)
def inside(lo,hi,rooms=BESIDE_BATTERY):
    """does this box (lowest and highest corner), as far as it reaches into the rooms' height, lie in one of them?"""
    return any(hi[2]<=z[0] or lo[2]>=z[1] or (x[0]<=lo[0] and hi[0]<=x[1] and y[0]<=lo[1] and hi[1]<=y[1]) for x,y,z in rooms.values())
