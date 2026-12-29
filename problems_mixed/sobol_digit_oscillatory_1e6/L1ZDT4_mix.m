function varargout = L1ZDT4_mix(varargin)
%L1ZDT4_MIX  Self-contained mixed-variable MOO adaptation of L1ZDT4.
%
% Source: L1ZDT4, n=10, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,704082.213588] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_42}, 42 levels, permuted embedding in [-5,5]
%   x3   D sorted nonuniform grid [-5,...,5], 66 values
%   x4   C [-2167322.71736,2167322.71736] -> orig [-5,5]
%   x5   D sorted nonuniform grid [-5,...,5], 53 values
%   x6   K labels {k6_1,...,k6_71}, 71 levels, permuted embedding in [-5,5]
%   x7   C [-4644283.82979,4644283.82979] -> orig [-5,5]
%   x8   K labels {k8_1,...,k8_48}, 48 levels, permuted embedding in [-5,5]
%   x9   D sorted nonuniform grid [-5,...,5], 74 values
%   x10  C [-1082865.17376,1082865.17376] -> orig [-5,5]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (convex). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: wholly in this problem, so the two fronts are the same.
%
% Usage:
%   PB = L1ZDT4_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = L1ZDT4_mix(xcell)              % also valid; PB is memoized persistently
%   PD = L1ZDT4_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;0.428995;0.772862;0.536604;0.582543;0.627620;0.549313;0.524176;0.625480;0.261000];   % see centre_shift
lb_orig = [ ...
    0; -5; -5; -5; -5; -5; -5; -5; ...
    -5; -5; ...
];
ub_orig = [ ...
    1; 5; 5; 5; 5; 5; 5; 5; ...
    5; 5; ...
];
lb_C_work = [ ...
    0; -5; -5; -2167322.717363272; -5; -5; -4644283.82979364; -5; ...
    -5; -1082865.173761011; ...
];
ub_C_work = [ ...
    704082.2135879957; 5; 5; 2167322.717363272; 5; 5; 4644283.82979364; 5; ...
    5; 1082865.173761011; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42'};
K2_embed  = [ ...
    1.840408694301255; -4.998653151509505; 2.318882008272857; 0.1119524923232715; -1.949473762604941; -4.900715433299229; -4.737275383646237; -1.330627702575213; ...
    -4.475972915282696; -3.421199024148772; -4.104763531017248; -4.962480009213577; 5; -0.9959635799659896; -4.574733484956953; 3.332961508686642; ...
    -4.85626781096746; -5; -4.93590166415535; -0.2749135886594631; -2.502729710501651; -4.801968301380754; -2.234168465025039; -4.981189092181604; ...
    1.380697337819521; 3.868982556650149; 0.9395316319356599; -4.364986746839664; -3.613331161465743; -0.6441397391074482; -2.992548547586181; -2.755429876855518; ...
    -4.992891291048712; -3.79108391739727; -4.241376958155433; 4.424595576678103; 0; -3.954782428352443; 0.5166914170711419; -1.648379956037224; ...
    2.816329908671618; -4.661686955142422; ...
];
D3_orig = [ ...
    -5; -4.994545487290409; -4.981006283552639; -4.960592923539758; -4.933860037790653; -4.901167002820426; -4.862776589558732; -4.81889417037428; ...
    -4.769687274569073; -4.715296717081105; -4.655843514532308; -4.591433465087036; -4.522160330971754; -4.448108135415514; -4.369352872012472; -4.285963809415614; ...
    -4.198004508567367; -4.105533630316823; -4.008605586730799; -3.907271073567743; -3.801577510856347; -3.691569411341309; -3.577288691550293; -3.458774936671574; ...
    -3.336065627848908; -3.209196338598233; -3.07820090562971; -2.943111578282791; -2.803959149957498; -2.660773074286404; -2.513581568291778; -2.362411704377369; ...
    -2.04823995512901; -1.885287192091484; -1.718454442845024; -1.547764140319468; -1.373237960966608; -1.194896870257718; -1.012761164306156; -0.8268505080369977; ...
    -0.6371839702702546; -0.4437800560371876; -0.2466567364092995; -0.04583147608536642; 0; 0.1586787410473178; 0.3668573881866646; 0.5786883735552939; ...
    0.7941560198556621; 1.013245045106949; 1.235940544744281; 1.462227974873295; 1.69209313658415; 1.925522161238639; 2.16250149665277; 2.403017894104496; ...
    2.647058396103198; 2.894610324863294; 3.145661271429725; 3.400199085407767; 3.658211865253833; 3.919687949087725; 4.184615905990183; 4.452984527752621; ...
    4.724782821048723; 5; ...
];
D5_orig = [ ...
    -5; -4.991849317398509; -4.971617674680099; -4.94111397487161; -4.901167002820426; -4.852313775133706; -4.794946950616842; -4.729373417360772; ...
    -4.655843514532308; -4.574567662003257; -4.485726695006281; -4.389478707820989; -4.285963809415614; -4.175307555766941; -4.057623504162063; -3.933015162803231; ...
    -3.801577510856347; -3.663398205274023; -3.518558554050193; -3.367134311896293; -3.209196338598233; -3.044811149585174; -2.874041380757138; -2.696946184291878; ...
    -2.513581568291778; -2.324000690289483; -1.926390025158692; -1.718454442845024; -1.504491378152562; -1.284542995799717; -1.058649750100552; -0.8268505080369977; ...
    -0.5891826598551209; -0.3456822187947584; -0.09638391131242052; 0; 0.1586787410473178; 0.4194733471456207; 0.685968578262381; 0.9581341058995685; ...
    1.235940544744281; 1.519359400243885; 1.808363020315714; 2.102924550773593; 2.403017894104496; 2.708617671272382; 3.019699186263976; 3.336238393123782; ...
    3.658211865253833; 3.985596766778256; 4.318370825794123; 4.656512309348727; 5; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49', 'k6_50', ...
    'k6_51', 'k6_52', 'k6_53', 'k6_54', 'k6_55', 'k6_56', 'k6_57', 'k6_58', 'k6_59', 'k6_60', ...
    'k6_61', 'k6_62', 'k6_63', 'k6_64', 'k6_65', 'k6_66', 'k6_67', 'k6_68', 'k6_69', 'k6_70', ...
    'k6_71'};
K6_embed  = [ ...
    -1.349238179907547; 3.370603292200594; -0.9566282387788094; -5; -3.793520633434614; 4.660564883900642; -4.562706173478693; -4.233924304619589; ...
    5; -0.100263458300363; -4.665156313056199; -0.5404327815435161; -4.882210345382965; -4.972500315903541; -3.890968250951766; 3.683006962557489; ...
    3.06485644880707; -3.232684424821168; -4.99478978415515; -4.945149489653036; 0.3642588643595834; -1.155856750395381; 1.634520370964685; -3.691252951408337; ...
    -2.230215630658988; -4.960189282944651; -4.789877775647699; -4.824115021707211; 4.002108238386658; -4.927230946418224; 4.327947529122463; -4.155070010939851; ...
    0; 0.6057684987925676; 1.367836273469187; -4.071673519026187; 0.8535046646697788; -2.691949346291945; -1.536822613310596; 2.765725275664881; ...
    -2.543483074263233; -4.854855797163867; -4.615922632557556; -0.3233687581648601; -0.7515031945324955; -3.584099388994917; -4.378302475702458; -4.906294581640932; ...
    -4.982246143127671; -4.443979234489329; -4.752038802134753; 0.1289302265512857; -2.389590248435655; -4.998031040906053; -4.989607771598195; 1.10751240268841; ...
    2.473168228357525; -4.308309978612777; 2.187143364868644; -1.894804147952125; -1.718660794325881; -2.065304805418679; -2.972827501243469; -3.471995434251864; ...
    -4.710497270749003; 1.907608335269508; -4.999626952010315; -3.35487781246581; -4.505419836771704; -2.835045159334869; -3.983662996529991; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48'};
K8_embed  = [ ...
    -1.595477942383464; -3.71341900882813; -4.896437998091137; -4.354963689527569; 0.6318266518496731; 4.008970690792028; -1.316732964749137; -1.025110235147205; ...
    -4.857314083306845; -4.756238484690429; -3.862441386474649; -2.585088742285309; 0; -4.986446353565553; 1.790615182805252; -4.45339647690311; ...
    -0.7204451532772733; -3.382741006434959; -4.810701503932609; -2.115009308869275; -4.000876547766664; -4.928463425239714; -4.999029567928503; 2.634198322040061; ...
    -3.007161425477046; -3.553589891407249; -4.994878028819167; -4.972966074032557; 3.535944143110727; -2.356141700560866; -5; -4.622427694776824; ...
    -4.542459875003672; -4.128951068672478; -0.4025761777722376; 4.496945308861587; 0.2734051962424431; -2.80203302999426; -4.24689921667; -4.693586718889442; ...
    1.390284560778079; 2.205205918447217; -4.95381582912095; -0.07134467912228093; 1.004070358058184; 5; -1.861512986828795; 3.077731890889478; ...
];
D9_orig = [ ...
    -5; -4.995573924154174; -4.984587508716899; -4.968023044667471; -4.946330588126798; -4.919801755926255; -4.888649774091087; -4.853041292463169; ...
    -4.813112253048052; -4.768976920424255; -4.720733493784963; -4.668467823273844; -4.61225599244738; -4.552166182132051; -4.488260057490162; -4.420593826716321; ...
    -4.349219066471352; -4.274183377225014; -4.195530911763721; -4.113302807267619; -4.027537542819037; -3.938271238378567; -3.845537907201019; -3.749369670770931; ...
    -3.64979694324148; -3.546848590817224; -3.440552070368012; -3.330933550688379; -3.218018019147739; -3.101829375958384; -2.982390517882563; -2.859723412879415; ...
    -2.733849166937031; -2.60478808412969; -2.472559720774182; -2.337182934423654; -2.057056291884812; -1.912341037574936; -1.764546634720722; -1.613689040467116; ...
    -1.459783728248341; -1.302845714011061; -1.142889580419156; -0.9799294992392982; -0.8139792520826585; -0.6450522496576658; -0.4731615496710173; -0.2983198734988877; ...
    -0.1205396217368468; 0; 0.06016711127448815; 0.2437885238613564; 0.4303130942884064; 0.6197295688199125; 0.8120269505075743; 1.007194488647944; ...
    1.205221668857915; 1.406098203721634; 1.609814023966337; 1.816359270128593; 2.025724284675745; 2.237899604550507; 2.452875954109325; 2.670644238427702; ...
    2.891195536947797; 3.114521097445763; 3.340612330297947; 3.569460803026889; 3.801058235109396; 4.035396493030493; 4.27246758556808; 4.512263659294492; ...
    4.754776994281945; 5; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
ProblemData = { ...
    [0; 704082.2135879957]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [-2167322.717363272; 2167322.717363272]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [-4644283.82979364; 4644283.82979364]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [-1082865.173761011; 1082865.173761011]; ... % x10 C
};
x_anchor = {352041.1067939979, 'k2_37', 0, 0, 0, 'k6_33', 0, 'k8_13', 0, 0};
anchors_set = [ ...
    0.5 0 1 0 0.25 0.75 1; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0; ...
    0 -5 5 0 0 0 0];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], []}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'L1ZDT4_mix';
PB.problem = 'L1ZDT4';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 10; PB.n = 10; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 4, 'D', 3, 'K', 3);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor; PB.centre_knots = centre_knots;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.D3_vals = D3_vals; PB.D3_orig = D3_orig;
PB.D5_vals = D5_vals; PB.D5_orig = D5_orig;
PB.K6_labels = K6_labels; PB.K6_embed = K6_embed;
PB.K8_labels = K8_labels; PB.K8_embed = K8_embed;
PB.D9_vals = D9_vals; PB.D9_orig = D9_orig;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'convex';
PB.pf_expression = 'f2 = 1 - sqrt(f1), f1 in [0,1]';
PB.ps_expression = 'x1 in [0,1], x_i = 0 for i = 2..n';
PB.ideal_point = [0;0];
PB.nadir_point = [1;1];
PB.reference_point_default = [1.1;1.1];
PB.continuous_front = 'whole';
PB.pareto_note = 'L1ZDT4_mix: The front of the continuous problem is wholly in this one, so it is also its front. ZDT4 functions of the linked variables y = A*x; same front as ZDT1. Ref: Deb et al. (2006).';
PB.core = @(xh) L1ZDT4_orig(xh);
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

function [xa, A] = move_anchors(xa, A, vt, PD, E, lb, ub, tk)
% x_anchor is the centre and anchors_set the reference values (end points, quarters), as the algorithm sees them:
% C keeps the value, D takes the nearest exposed value, K the level whose hidden position is nearest.
for j = 1:numel(vt)
    if vt{j} == 'C' || isnan(tk(j)), continue; end
    a = lb(j); b = ub(j);
    if vt{j} == 'D'
        s = PD{j}{1}; s = s(:); w = s;
    else
        w = E{j}(:); s = exposed_grid(w, a, b, tk(j));
    end
    [~, i] = min(abs(s - (a + b)/2));
    if vt{j} == 'D', xa{j} = s(i); else, xa{j} = PD{j}{i}; end
    for c = 1:size(A, 2)
        [~, i] = min(abs(s - A(j, c))); A(j, c) = w(i);
    end
end
end

function u = centre_shift(t, tk)
% Coordinate-wise increasing piecewise-affine bijection of [0,1] with T(0) = 0, T(tk) = 1/2, T(1) = 1
% (identity where tk is NaN). It moves the optimum away from the centre and keeps the Pareto front.
u = t;
for i = 1:numel(t)
    if isnan(tk(i)), continue; end
    if t(i) <= tk(i)
        u(i) = 0.5*(t(i)/tk(i));
    else
        u(i) = 1 - 0.5*((1 - t(i))/(1 - tk(i)));
    end
end
end

function s = exposed_grid(v, a, b, tk)
% Values shown to the algorithm for the grid v of [a,b]: inverse of centre_shift, end points kept exactly.
u = (v - a)/(b - a);
s = a + (2*u*tk)*(b - a);
i = u > 0.5;
s(i) = b - (2*(1 - u(i))*(1 - tk))*(b - a);
s(v == a) = a; s(v == b) = b;
end

function v = from_grid(val, grid, orig, name)
v = check_D(val, grid, name);
v = orig(find(grid == v, 1));
end

function F = objective(xr, PB)
xh = decode(xr, PB);
F = PB.core(xh);
F = F(:);
end

function xh = decode(xr, PB)
if ~iscell(xr) || numel(xr) ~= 10
    error('L1ZDT4_mix: input must be a cell array with exactly 10 entries.');
end
xh = zeros(10,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1), PB.centre_knots(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
xh(3) = from_grid(xr{3}, PB.D3_vals, PB.D3_orig, 'x3');
tmp = check_C(xr{4}, PB.lb_C_work(4), PB.ub_C_work(4), 'x4');
xh(4) = map_C_to_orig(tmp, PB.lb_C_work(4), PB.ub_C_work(4), PB.lb_orig(4), PB.ub_orig(4), PB.centre_knots(4));
xh(5) = from_grid(xr{5}, PB.D5_vals, PB.D5_orig, 'x5');
xh(6) = check_K(xr{6}, PB.K6_labels, PB.K6_embed, 'x6');
tmp = check_C(xr{7}, PB.lb_C_work(7), PB.ub_C_work(7), 'x7');
xh(7) = map_C_to_orig(tmp, PB.lb_C_work(7), PB.ub_C_work(7), PB.lb_orig(7), PB.ub_orig(7), PB.centre_knots(7));
xh(8) = check_K(xr{8}, PB.K8_labels, PB.K8_embed, 'x8');
xh(9) = from_grid(xr{9}, PB.D9_vals, PB.D9_orig, 'x9');
tmp = check_C(xr{10}, PB.lb_C_work(10), PB.ub_C_work(10), 'x10');
xh(10) = map_C_to_orig(tmp, PB.lb_C_work(10), PB.ub_C_work(10), PB.lb_orig(10), PB.ub_orig(10), PB.centre_knots(10));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 10, error('L1ZDT4_mix: the point must have 10 numbers.'); end
xr = cell(1, 10);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
xr{3} = PB.D3_vals(level_of(xo(3), PB.D3_orig, 'x3'));
t = centre_shift_inverse((xo(4) - PB.lb_orig(4))/(PB.ub_orig(4) - PB.lb_orig(4)), PB.centre_knots(4)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{4} = PB.lb_C_work(4) + t*(PB.ub_C_work(4) - PB.lb_C_work(4)); if t == 1, xr{4} = PB.ub_C_work(4); end
xr{5} = PB.D5_vals(level_of(xo(5), PB.D5_orig, 'x5'));
xr{6} = PB.K6_labels{level_of(xo(6), PB.K6_embed, 'x6')};
t = centre_shift_inverse((xo(7) - PB.lb_orig(7))/(PB.ub_orig(7) - PB.lb_orig(7)), PB.centre_knots(7)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{7} = PB.lb_C_work(7) + t*(PB.ub_C_work(7) - PB.lb_C_work(7)); if t == 1, xr{7} = PB.ub_C_work(7); end
xr{8} = PB.K8_labels{level_of(xo(8), PB.K8_embed, 'x8')};
xr{9} = PB.D9_vals(level_of(xo(9), PB.D9_orig, 'x9'));
t = centre_shift_inverse((xo(10) - PB.lb_orig(10))/(PB.ub_orig(10) - PB.lb_orig(10)), PB.centre_knots(10)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{10} = PB.lb_C_work(10) + t*(PB.ub_C_work(10) - PB.lb_C_work(10)); if t == 1, xr{10} = PB.ub_C_work(10); end
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('L1ZDT4_mix: %s=%.16g is not one of its original values.', name, v); end
end

function t = centre_shift_inverse(u, tk)
% Inverse of centre_shift: fraction of the original interval -> fraction of the working interval.
t = u;
for i = 1:numel(u)
    if isnan(tk(i)), continue; end
    if u(i) <= 0.5
        t(i) = 2*u(i)*tk(i);
    else
        t(i) = 1 - 2*(1 - u(i))*(1 - tk(i));
    end
end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('L1ZDT4_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('L1ZDT4_mix: %s=%g outside [%g,%g].', name, val, a, b);
end
v = double(val);
end

function xorig = map_C_to_orig(xwork, lbw, ubw, lbo, ubo, tk)
if abs(ubw - lbw) <= 1e-14
    t = 0;
else
    t = (xwork - lbw) / (ubw - lbw);
end
t = max(0, min(1, t));
t = centre_shift(t, tk);
xorig = lbo + t * (ubo - lbo);
end

function v = check_D(val, grid, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('L1ZDT4_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('L1ZDT4_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('L1ZDT4_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('L1ZDT4_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = L1ZDT4_orig(x)
% L1ZDT4 - Linkage L1 variant of ZDT4
%
% As described by K. Deb, A. Sinha and S. Kukkonen in "Multi-objective
% test problems, linkages, and evolutionary methodologies", GECCO'06:
% Proceedings of the 8th Annual Conference on Genetic and Evolutionary
% Computation, 1141-1148, 2006.
%
% Example T4 (ZDT4), with linkage L1.
%
% This file is part of a collection of problems developed for
% derivative-free multiobjective optimization in
% A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
% Direct Multisearch for Multiobjective Optimization, 2011.
%
% Converted to MATLAB format by J. F. A. Madeira in 2025.
% Problem dimensions
%
%   Bounds: x1 in [0,1], x2 in [-5,5], x3 in [-5,5], x4 in [-5,5], x5 in [-5,5], x6 in [-5,5], x7 in [-5,5], x8 in [-5,5], x9 in [-5,5], x10 in [-5,5]
%
n = 10;  % number of variables
m = 2;   % number of objectives
% Bounds
lb = zeros(n, 1);
ub = ones(n, 1);
lb(1) = 0.0;
ub(1) = 1.0;
lb(2:n) = -5.0;
ub(2:n) = 5.0;
% Linkage matrix A (10x10)
A = [
    1.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000   0.0000000;
    0.0000000   0.8840430  -0.2729510  -0.9938220   0.5111970  -0.0997948  -0.6597560   0.5754960   0.6756170   0.1803320;
    0.0000000  -0.4927220   0.0646786  -0.6665030  -0.9457160  -0.3345820   0.6118940   0.2810320   0.5087490  -0.0265389;
    0.0000000   0.3088610  -0.0437502  -0.3742030   0.2073590  -0.2194330   0.9141040   0.1844080   0.5205990  -0.8856500;
    0.0000000  -0.7089480  -0.3790200   0.5765780   0.0194674  -0.4702620   0.5725760   0.3512450  -0.4804770   0.2382610;
    0.0000000  -0.8273020   0.6692480   0.4944750   0.6917150  -0.1985850   0.0492812   0.9596690   0.8840860  -0.2186320;
    0.0000000  -0.7159970   0.2207720   0.6923560   0.6464530  -0.4017240   0.6154430  -0.0601957  -0.7481760  -0.2079870;
    0.0000000   0.6137320  -0.5257120  -0.9957280   0.3896330  -0.0641730   0.6621310  -0.7070480  -0.3404230   0.6062400;
    0.0000000  -0.1604460  -0.3945850  -0.1675810   0.0679849   0.4497990   0.7335050  -0.00918638  0.00446808  0.4043960;
    0.0000000   0.1627110   0.2944540  -0.5633450  -0.1149930   0.5495890  -0.7751410   0.6777260   0.6107150   0.0850755
];
% If no input, return []
if nargin == 0
    f = [];
    return;
end
% Ensure x is a column vector
x = x(:);
% Variable transformation: y = A * x
y = A * x;
% Objective functions
f1 = y(1)^2;
% g(x)
gx = 1 + 10*(n-1);
for i = 2:n
    gx = gx + (y(i)^2 - 10*cos(4*pi*y(i)));
end
% h function
h = 1 - sqrt(f1/gx);
% Second objective
f2 = gx * h;
% Output
f = [f1; f2];
end
