function varargout = Deb213_mix(varargin)
%DEB213_MIX  Self-contained mixed-variable MOO adaptation of Deb213.
%
% Source: Deb213, n=2, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0.1,1] -> orig [0.1,1]
%   x2   K labels {k2_1,...,k2_72}, 72 levels, permuted embedding in [0,1]
%
% Usage:
%   PB = Deb213_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = Deb213_mix(xcell)              % also valid; PB is memoized persistently
%   PD = Deb213_mix('ProblemData')
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0.1; 0];
ub_orig = [1; 1];
lb_C_work = [0.1; 0];
ub_C_work = [1; 1];
var_types = {'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72'};
K2_embed  = [ ...
    0.3715479095108833; 0.2836470427345478; 0.6676409462507181; 0.03712222300205929; 0.1166098288770818; 0.1264943053391115; 0.005301465406398577; 0.2374296869736769; ...
    0.641246180066998; 0.04780264776863484; 0.01699980769597337; 0.4735741493009729; 0.6946588405222971; 0.5418142435619597; 0.4106298865937091; 0.8700806083403044; ...
    0.9665298231253427; 0.07404350063566521; 0.9337224068527386; 0.1368510167117807; 0.5; 0.2677079196594507; 3.605620074871248e-05; 0.1071912260247979; ...
    0.2092493419222423; 0.0239661892714645; 0.5903092882306267; 0.2523038875464156; 0.8090437719463051; 0.3347264227008597; 0.009056908143247644; 0.01138472140429986; ...
    0.839238518371681; 0.08972552294581915; 0.00703334604873933; 0.08166500328796029; 0.001004439867907513; 0.7223039965940329; 0.3171512202074458; 0.7794924276996777; ...
    0; 0.4957264024690839; 0.1959322676667709; 0.05374106521430463; 0.03236364095164296; 0.4310304714870321; 0.06008891981967662; 0.518471617136802; ...
    0.001715963214260423; 0.4520103566993371; 0.3528570176246713; 0.06685390340289574; 0.0005035828998968382; 0.0982320024199609; 1; 0.3001264397649379; ...
    0.750580507712838; 0.9015739475445211; 0.00265792648057533; 0.01402862006948762; 0.3908039393203123; 0.6154703667087315; 0.5657586828206648; 0.04226575248014429; ...
    0.2230799790092778; 0.1476861982667263; 0.02798130216972704; 0.003847824531400023; 0.1708163210284259; 0.02030893963379334; 0.0001903057684813667; 0.1590059656936997; ...
];
ProblemData = { ...
    [0.1; 1]; ... % x1 C
    K2_labels; ... % x2 K
};
x_anchor = {0.5500000000000002, 'k2_21'};
anchors_set = [0.55 0.1 1; 0.5 0 1];

PB = struct();
PB.name = 'Deb213_mix';
PB.problem = 'Deb213';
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
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'convex';
PB.ideal_point = [0.1;0.1];
PB.nadir_point = [1;1];
PB.core = @(xh) Deb213_orig(xh);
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
    error('Deb213_mix: input must be a cell array with exactly 2 entries.');
end
xh = zeros(2,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val)
    error('Deb213_mix: %s must be a real scalar.', name);
end
if val < a || val > b
    error('Deb213_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('Deb213_mix: %s must be a real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('Deb213_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('Deb213_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('Deb213_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = Deb213_orig(x)
%###############################################################################
%
%   As described by K. Deb in "Multi-objective Genetic Algorithms: Problem
%   Difficulties and Construction of Test Problems", Evolutionary Computation 
%   7(3): 205-230, 1999.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   J. F. A. Madeira
%   Discrete Direct Multisearch for Multiobjective Optimization, 2021.
%
%   Written by the authors in February 24, 2021.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 2
% - Number of objectives: 2
%   Bounds: x1 in [0.1,1], x2 in [0,1]
%
%
M = 2; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 2
    error('Deb213 requires exactly 2 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% h function (penalty for x1 = 0)
if x(1) == 0
    h = 1e20;
else
    h = 1;
end
% g function
gx = 2 - exp(-((x(2)-0.2)/0.004)^2) - 1.9*exp(-((x(2)-0.6)/0.4)^2);
% Objective functions
ff1 = x(1) * h;
ff2 = (gx/x(1)) * h;
f(1) = ff1;
f(2) = ff2;
end

