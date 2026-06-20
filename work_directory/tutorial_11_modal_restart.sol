#
#  Modal dynamics restart from saved eigenmodes (tutorial_11).
#
#  Prerequisite: run Eigenmodes once on tutorial_11.sol to create
#    tutorial_11.tutorial_11-1.modes
#
#  INCLUDE pulls mesh, materials, BCs, loads from tutorial_11.sol
#  but ignores its SOLUTION / RESULTS blocks.
#
#  Run from Tutorials_OLD/ so table paths resolve.
#
INCLUDE, tutorial_11.sol

SOLUTION, tutorial_11-dyn-restart, ModalDynamic
	MESHES, 999
	MODES, file, tutorial_11.tutorial_11-1.modes
	LOADS, dynamic_load-1
	BOUNDARIES, boundary-1
	CONSTRAINTS, touchlock-1
	DAMPINGS, damp_1
RESULTS, tutorial_11-dyn-restart
	DISPLACEMENT, plot, 4, text, 4
	VELOCITY, plot, 4, text, 4
	ACCELERATION, plot, 4, text, 4
#	STRESS, plot, 4, text, 4
	MODESHAPES, 8
