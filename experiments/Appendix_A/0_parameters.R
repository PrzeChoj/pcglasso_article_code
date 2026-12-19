M <- 10
p_vec <- c(50, 100, 150, 200, 250)
lambda_vec <- c(0.1, 0.2)
alpha_vec <- c(0, 0.5)
tolerance_fast <- 1e-8
threshold_carter <- 1e-5
strict_tolerance <- 1e-10
max_cycles <- 20000
graph_structure_vec <- c("hub_1", "hub_09", "AR2", "random")
solver_vec <- c("pcglassoFast_Primal", "pcglassoFast_Dual", "pcglasso")
starting_point_vec <- c("C", "I")

# Analysis parameters
target_gap <- 1e-4
target_grid <- 10^seq(3, -8, by = -0.05)
