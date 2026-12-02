function G = gas_library(name)
%GAS_LIBRARY  Perfect-gas models for the jet lab.   G = jet.gas_library('Air')   or   names = jet.gas_library()
%   Every gas is treated as a calorically perfect gas with constant ratio of specific heats gamma and gas constant R = Ru/MW.
%   The "hot product" entries are generic combustion-product mixtures with an effective gamma and molecular weight; they are
%   approximations for a teaching model, not equilibrium-chemistry results.
Ru = 8314.46;                                   % J/(kmol K)
tbl = {
 'Air',                    1.40, 28.97,  300;
 'Nitrogen',               1.40, 28.01,  300;
 'Carbon dioxide',         1.29, 44.01,  300;
 'Hydrogen (cold)',        1.41,  2.016, 300;
 'Helium',                 1.667, 4.003, 300;
 'Hot products, kerosene/O2 (generic)', 1.22, 24.5, 3500;
 'Hot products, methane/O2 (generic)',  1.20, 21.5, 3500;
 'Hot products, hydrogen/O2 (generic)', 1.20, 13.5, 3000};
if nargin < 1, G = tbl(:,1); return, end
k = find(strcmpi(tbl(:,1), name), 1);
if isempty(k), error('jet:gas', 'unknown gas "%s"', name); end
G = struct('name', tbl{k,1}, 'gamma', tbl{k,2}, 'MW', tbl{k,3}, 'R', Ru/tbl{k,3}, 'T0_default', tbl{k,4});
G.cp = G.gamma*G.R/(G.gamma-1);  G.cv = G.R/(G.gamma-1);
end
