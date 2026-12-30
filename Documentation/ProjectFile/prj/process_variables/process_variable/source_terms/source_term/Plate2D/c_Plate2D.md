Models elastic Euler-Bernoulli line reinforcement bonded to a planar bulk mesh.

The line mesh requires `bulk_node_ids`. Set `component` to `0` once to assemble
both displacement components. Shared network rotations are eliminated with zero
applied nodal moments.

The line mesh must consist of two-node line elements at constant z, and every
node must belong to an element; higher-order beam elements are not supported.
Requires the Newton nonlinear solver; Picard aborts. The condensed stiffness is
dense in the number of line nodes (memory grows with the square, set-up time
with the cube), so keep the line mesh small. Currently supported for serial
planar mechanics only.
