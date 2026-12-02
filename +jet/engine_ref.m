function [N, in] = engine_ref()
%ENGINE_REF  The reference engine of the precomputed library: generic kerosene/O2 products, 10 kN, p0 7.2 MPa, bell nozzle
%   optimised for 60 kPa ambient.   [N, in] = jet.engine_ref()
in = struct('gas', 'Hot products, kerosene/O2 (generic)', 'p0', 7.2e6, 'pa', 60e3, 'F', 1e4, 'eps', 'optimal', 'type', 'bell', 'alpha', 8, 'CR', 4);
G = jet.gas_library(in.gas);  in.T0 = G.T0_default;
N = jet.size_nozzle(in);
end
