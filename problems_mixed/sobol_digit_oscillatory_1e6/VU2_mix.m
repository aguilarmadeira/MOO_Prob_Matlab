function varargout = VU2_mix(varargin)
%VU2_MIX  Self-contained mixed-variable MOO adaptation of VU2.
%
% Source: VU2, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-3,3] -> orig [-3,3]
%   x2   K labels {k2_1,...,k2_61}, 61 levels, permuted embedding in [-3,3]
%
% Usage:
%   PB = VU2_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = VU2_mix(xcell)              % also valid; PB is memoized persistently
%   PD = VU2_mix('ProblemData')
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-3; -3];
ub_orig = [3; 3];
lb_C_work = [-3; -3];
ub_C_work = [3; 3];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61'};
K2_embed  = [ ...
    -1.239182883251207; 2.762793762138654; -2.784619058438056; -2.117202116152966; -1.119504115821591; -2.84722499908276; -2.965420114931462; -2.999675967740284; ...
    -1.672763864204944; -2.897687029518786; -0.3028037769370249; -2.036686770395794; -2.666387540693598; -3; -2.817486272393784; 1.255947619394203; ...
    -2.334580950571059; -2.952356438566238; 2.084397708059742; 3; -1.770138193467936; -2.995474367747591; -0.1498043492825571; 0.6902759385836639; ...
    -2.709152281925895; -2.998289747479839; 2.305030719391635; 2.531149970639501; -2.918606776344902; 1.455026959502192; -2.990973233080911; -1.464896540683894; ...
    -2.193648710885464; -2.26608752432066; 0; -2.97611356976679; -0.9952100278267988; -2.936792258579376; -1.952043044706026; -1.354296639723356; ...
    0.1710788825000868; -2.459988904301461; 1.062156695790144; 0.3390514311387651; -2.873926665388619; 1.869212230957086; -2.748535775163024; 1.659435165398929; ...
    -0.7325786655541497; -1.571034626441364; -0.4509019167194976; -2.570403990015164; -2.984578867813035; 0.8736132698952348; -0.5941446866359321; 0.008141647817630826; ...
    0.5121027988018669; -0.8662511191949998; -2.620163328350395; -2.51703622568898; -2.399192900510417; ...
];
ProblemData = { ...
    [-3; 3]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0, 'k2_35'};
anchors_set = [0 -3 3; 0 -3 3];

PB = struct();
PB.name = 'VU2_mix';
PB.problem = 'VU2';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 2; PB.n = 2; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 0, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.ideal_point = [];
PB.nadir_point = [];
PB.core = @(xh) VU2_orig(xh);
PB.decode = @(xr) decode(xr, PB);
PB.func_F = @(xr) objective(xr, PB);
PB_cached = PB;
else
    PB = PB_cached;
end

if nargin == 0
    varargout{1} = PB; return
end
arg1 = varargin{1};
if ischar(arg1) || (isstring(arg1) && isscalar(arg1))
    key = lower(char(arg1));
    switch key
        case {'problemdata','bounds','domain'}
            varargout{1} = PB.ProblemData; return
        case 'var_types'
            varargout{1} = PB.var_types; return
        case 'info'
            varargout{1} = PB; return
        otherwise
            error('Unknown string argument: %s', char(arg1));
    end
end
varargout{1} = PB.func_F(arg1);
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 2
    error('VU2_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val)
    error('VU2_mix: %s must be a real scalar.', name);
end
if val < a || val > b
    error('VU2_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val)
    error('VU2_mix: %s must be a real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('VU2_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('VU2_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('VU2_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = VU2_orig(x)
% VU2 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example VU2, see the previous cited paper for the original reference.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2010.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [-3,3], x2 in [-3,3]
%
%
%   Input: x is a 2-dimensional vector
%   Output: f is a 2-dimensional vector with the function values
% Objective function 1
f1 = x(1) + x(2) + 1;
% Objective function 2
f2 = x(1)^2 + 2*x(2) - 1;
% Vector of objective functions
f = [f1; f2];
% This problem has no inequality constraints
end

