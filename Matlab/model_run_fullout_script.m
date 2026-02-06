% MODEL_RUN_FULLOUT_SCRIPT   Generate MEX-function model_run_fullout_mex from
%  model_run_fullout.
% 
% Script generated from project 'model_run_fullout.prj' on 06-Apr-2017.
% 
% See also CODER, CODER.CONFIG, CODER.TYPEOF, CODEGEN.

%% Create configuration object of class 'coder.MexCodeConfig'.
cfg = coder.config('mex');
%cfg.GenerateReport = true;

%% Define argument types for entry-point 'model_run_fullout'.
ARGS = cell(1,1);
ARGS{1} = cell(3,1);
ARGS{1}{1} = coder.typeof(0,[1 30],[0 1]);
ARGS{1}{2} = coder.typeof('X',[1 50],[0 1]);
ARGS{1}{3} = coder.typeof('X',[1 50],[0 1]);
ARGS{1}{4} = coder.typeof(0);
ARGS{1}{5} = coder.typeof('X',[1 50],[0 1]);

%% Invoke MATLAB Coder.
codegen -config cfg model_run_fullout -args ARGS{1}
