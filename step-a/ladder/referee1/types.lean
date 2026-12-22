import YMLadder
/-! Full types of the final statements, with every argument Lean really has. -/
open QV.Ladder QV.LatticeGauge
#print RangeTransport
#print OrbitTransport
#print Chain
#print FreeDoubling
#print boxSize
#print boxNumber
#check @gap_of_transport
#check @tail_of_transport
#check @gap_on_orbits
#check @gap_of_orbit_transport
#check @orbit_transport_iff_ranges
#check @gap_of_chains
#check @chain_iff_box
#check @transport_zero
#check @boxNumber_small
#check @window_too_short
#print SU2Transport
#check @SU2_gap_of_transport
#check @point_base_insufficient
#check @run_rangeTransport
#check @run_not_rangeTransport
#check @passes_of_transport
