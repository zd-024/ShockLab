% RUN_SUBMISSION  Reproduce every result of the nozzle / plume portion in one go (about 75 minutes), then collect the outputs in results/.
%   1  xcheck             solver regression against the independent Python implementation (must print XCHECK PASS)
%   2  run_nozzle_cases   nozzle + plume CFD at 30 kPa and 101 kPa ambient, figures and logs
%   3  analyze_cases      shock-cell spacing, Mach disk, mass-flow history
%   4  throat_study       throat mass flow vs resolution
%   5  refine_study      interior mesh refinement study (about 25 minutes)
%   6  shocklab selftest  drives every tab of the app programmatically
clear; close all; clc;
xcheck;
run_nozzle_cases;
analyze_cases;
throat_study;
refine_study;
shocklab('selftest');
if ~exist('results', 'dir'), mkdir results; end
files = [dir('nozzle_*kPa.png'); dir('nozzle_case_*.mat'); dir('*_log.txt'); dir('test_*.png')];
for k = 1:numel(files), copyfile(files(k).name, fullfile('results', files(k).name)); end
fprintf('\nSUBMISSION RUN DONE: %d result files in results/\n', numel(files));
