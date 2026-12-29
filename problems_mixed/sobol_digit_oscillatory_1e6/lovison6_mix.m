function varargout = lovison6_mix(varargin)
%LOVISON6_MIX  Self-contained mixed-variable MOO adaptation of lovison6.
%
% Source: lovison6, n=3, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [-1,4] -> orig [-1,4]
%   x2   K labels {k2_1,...,k2_29}, 29 levels, permuted embedding in [-1,4]
%   x3   D sorted nonuniform grid [-1,...,4], 112 values
%
% Pareto front of this mixed problem: not given here. See PB.pareto_note.
% Front of the continuous problem: not compared with this problem.
% x1 is the only continuous variable, so there is nothing to scale: this problem is the same in the eight strategies.
%
% Usage:
%   PB = lovison6_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = lovison6_mix(xcell)              % also valid; PB is memoized persistently
%   PD = lovison6_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [-1; -1; -1];
ub_orig = [4; 4; 4];
lb_C_work = [-1; -1; -1];
ub_C_work = [4; 4; 4];
var_types = {'C', 'K', 'D'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29'};
K2_embed  = [ ...
    -0.8760194010673767; -0.9765100690339927; -0.9983181365636974; -0.9911230715638358; 0.3052048757821724; -0.6719252913894176; -0.8205158820317133; -0.9199578511275052; ...
    2.453804167634754; -0.4689527386473737; 0.1179174900900977; 3.185301646100297; -0.9531472908204659; -1; 0.9715117574252961; -0.7527099183858519; ...
    -0.3456264757041684; 3.582091560238131; 0.5096217363982689; 2.809313799110186; 1.506784706514693; 1.802884249396284; 1.5; 1.229783609228242; ...
    0.7315886933447022; 2.118441027413454; -0.2070336198953175; -0.5775350054699258; 4; ...
];
D3_vals = [ ...
    -1; -0.9989591488113252; -0.9963755456455669; -0.9924801894211888; -0.9873789168804284; -0.9811403056383436; -0.9738144986589429; -0.9654406858910765; ...
    -0.9560508359233992; -0.9456718196064157; -0.9343267297994693; -0.9220357553170313; -0.9088167882294053; -0.894685862173781; -0.8796574785413955; -0.8637448554442303; ...
    -0.8469601218268857; -0.8293144715792212; -0.8108182878220468; -0.7914812445158517; -0.7713123905337179; -0.7503202199695627; -0.7285127314971391; -0.7058974789150103; ...
    -0.6824816145198359; -0.6582719265873647; -0.6332748719693575; -0.6074966046093631; -0.5809430006229439; -0.553619680466061; -0.5255320286199195; -0.4966852111451973; ...
    -0.4670841913985005; -0.4367337441556327; -0.4056384683471775; -0.3738027985800632; -0.3412310155926305; -0.3079272557691571; -0.2738955198218718; -0.2391396807335385; ...
    -0.2036634910411362; -0.1674705895305707; -0.1305645074034019; -0.09294867396892414; -0.05462642190843336; -0.0156009921529191; 0.02412446158939208; 0.064546868623371; ...
    0.1056632373465307; 0.1474706515922501; 0.189966267213876; 0.2331473088892964; 0.2770110671276766; 0.3215548954618948; 0.3667762078118415; 0.4592412274435187; ...
    0.5064800429028036; 0.554386554458298; 0.6029584435247375; 0.6521934390035935; 0.7020893155298311; 0.7526438918112732; 0.8038550290542565; 0.8557206294697792; ...
    0.9082386348548379; 0.961407025244051; 1.015223817627072; 1.069687064727646; 1.124794853840472; 1.180545305722331; 1.236936573534213; 1.293966841831405; ...
    1.351634325598711; 1.409937269328219; 1.468873946137163; 1.5; 1.528442656923636; 1.588641729558044; 1.649469518108347; 1.710924402097246; ...
    1.773004785789632; 1.835709097508659; 1.899035788979007; 1.962983334695877; 2.027550231318447; 2.092734997086545; 2.158536171259398; 2.224952313575345; ...
    2.291982003731543; 2.35962384088266; 2.427876443157688; 2.496738447194013; 2.56620850768794; 2.636285296960927; 2.706967504540803; 2.778253836757316; ...
    2.850143016351355; 2.922633782097253; 2.995724888437616; 3.069415105130105; 3.143703216905704; 3.218588023137952; 3.294068337522706; 3.370142987767994; ...
    3.446810815293533; 3.524070674939534; 3.601921434684412; 3.680361975371066; 3.759391190441356; 3.839007985678488; 3.919211278956993; 4; ...
];
ProblemData = { ...
    [-1; 4]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
};
x_anchor = {1.5, 'k2_23', 1.5};
anchors_set = [1.5 -1 4; 1.5 -1 4; 1.5 -1 4];

PB = struct();
PB.name = 'lovison6_mix';
PB.problem = 'lovison6';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 3; PB.n = 3; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 1, 'D', 1, 'K', 1);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.D3_vals = D3_vals;
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.pf_expression = '';
PB.ps_expression = '';
PB.ideal_point = [];
PB.nadir_point = [];
PB.reference_point_default = [];
PB.continuous_front = 'not determined';
PB.pareto_note = 'lovison6_mix: Pareto front of the mixed problem not given here.';
PB.core = @(xh) lovison6_orig(xh);
PB.decode = @(xr) decode(xr, PB);
PB.encode = @(xo) encode(xo, PB);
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
if ~iscell(xr) || numel(xr) ~= 3
    error('lovison6_mix: input must be a cell array with exactly 3 entries.');
end
xh = zeros(3,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
xh(3) = check_D(xr{3}, PB.D3_vals, 'x3');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 3, error('lovison6_mix: the point must have 3 numbers.'); end
xr = cell(1, 3);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
xr{3} = PB.D3_vals(level_of(xo(3), PB.D3_vals, 'x3'));
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('lovison6_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('lovison6_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('lovison6_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('lovison6_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('lovison6_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('lovison6_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('lovison6_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = lovison6_orig(x)
% LOVISON6 function
%
%   As described by A. Lovison in "A synthetic approach to multiobjective
%   optimization", http://arxiv.org/abs/1002.0093v1. Published as "Singular
%   Continuation: Generating Piecewise Linear Approximations to Pareto Sets via
%   Global Analysis", SIAM J. Optim. 21(2): 463-490, 2011.
%
%   Example 6.
%
%   In the above paper/papers the variables bounds were not set.
%   We considered -1<=x[i]<=4, i=1,2,3.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: x is a 3-dimensional vector
%   Output: f is a 3-dimensional vector with the function values
% Note: this is originally a maximization problem, 
% but to stay consistent with the interface of the DMS collection
% it is converted to minimization by multiplying by -1.
% Problem parameters
%
%   Bounds: x1 in [-1,4], x2 in [-1,4], x3 in [-1,4]
%
n = 3;   % number of variables
m = 4;   % number of functions used in the objectives
pi = 4*atan(1);
% Matrix C (distinct non-collinear points)
C = [
    0.218418, -0.620254, 0.843784, 0.914311;
    -0.788548, 0.428212, 0.103064, -0.47373;
    -0.300792, -0.185507, 0.330423, 0.151614
];
% Matrix alpha (negative definite diagonal)
alpha = [
    0.942022, 0.363525, 0.00308876;
    0.755598, 0.450103, 0.170122;
    0.787748, 0.837808, 0.590166;
    0.203093, 0.253639, 0.532339
];
% Vector beta
beta = [-0.666503; -0.945716; -0.334582; 0.611894];
% Vector gamma
gamma = [0.281032; 0.508749; -0.0265389; -0.920133];
% Calculate the functions f(j)
f_aux = zeros(m,1);
for j = 1:m
    f_aux(j) = 0;
    for i = 1:n
        f_aux(j) = f_aux(j) + (-alpha(j,i)*(x(i)-C(i,j))^2);
    end
end
% Objective function 1
f1 = -(f_aux(1) + beta(1)*exp(f_aux(4)/gamma(1)));
% Objective function 2
f2 = -(f_aux(2) + beta(2)*sin(pi*(x(1)+x(2))/gamma(2)));
% Objective function 3
f3 = -(f_aux(3) + beta(3)*cos(pi*(x(1)-x(2))/gamma(3)));
% Vector of objective functions
f = [f1; f2; f3];
% This problem has no inequality constraints
% The bound constraints are handled by the optimization algorithm
end

