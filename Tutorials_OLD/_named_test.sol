
SOLUTION, test_static, Static
	MESHES, all_elements
	LOADS, ld1
	BOUNDARIES, bc1
RESULTS, test_static
	DISPLACEMENT, plot, 1
MATERIAL, Isotropic, steel, 210000000000.0, 0.3, 7850.0
SECTION, SolidSect, 0, steel
BOUNDARY, Displacement, bc1, fixed_base, 0., 1, 2, 3
LOAD, Force, ld1, load_top, 100., 0., 0., -1.
SET_NODES, fixed_base, 1, 2, 3
SET_NODES, load_top, 4
SET_ELEMENTS, all_elements, 1
NODE, 1, 0., 0., 0.
NODE, 2, 1., 0., 0.
NODE, 3, 0., 1., 0.
NODE, 4, 0., 0., 1.
ELEMENT, TET4N, 1, 0, 1, 2, 3, 4
