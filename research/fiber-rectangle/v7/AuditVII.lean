import NCV.OrbitVII
import NCV.DiagramVII
import NCV.CutVII
import NCV.CubeVII

-- Exact statements, including the hypotheses of the diagram bounds.
#check NCV.OrbitVII.kernel_convolution
#check NCV.OrbitVII.project_project
#check NCV.OrbitVII.response_covariance
#check NCV.CutVII.one_cut
#check NCV.CubeVII.cube
#check NCV.CubeVII.cube_energy
#check NCV.DiagramVII.EdgeEven.run_mate
#check NCV.DiagramVII.paired_defect
#check NCV.DiagramVII.gram_cost
#check NCV.DiagramVII.entry_cost
#check NCV.DiagramVII.residual_cost

#print axioms NCV.OrbitVII.neg_shift
#print axioms NCV.OrbitVII.sum_response
#print axioms NCV.OrbitVII.kernel_extract
#print axioms NCV.OrbitVII.kernel_convolution
#print axioms NCV.OrbitVII.project_character
#print axioms NCV.OrbitVII.project_project
#print axioms NCV.OrbitVII.project_idempotent
#print axioms NCV.OrbitVII.response_covariance
#print axioms NCV.CutVII.one_cut
#print axioms NCV.DiagramVII.first_branch
#print axioms NCV.DiagramVII.EdgeEven.branch_high
#print axioms NCV.DiagramVII.EdgeEven.run_mate
#print axioms NCV.DiagramVII.paired_defect
#print axioms NCV.DiagramVII.gram_cost
#print axioms NCV.DiagramVII.entry_cost
#print axioms NCV.DiagramVII.residual_cost
#print axioms NCV.CubeVII.mem_survivors
#print axioms NCV.CubeVII.cube
#print axioms NCV.CubeVII.cube_energy
