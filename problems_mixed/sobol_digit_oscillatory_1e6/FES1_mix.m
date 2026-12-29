function varargout = FES1_mix(varargin)
%FES1_MIX  Self-contained mixed-variable MOO adaptation of FES1.
%
% Source: FES1, n=10, m=2, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,463.258441256] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_55}, 55 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 41 values
%   x4   C [0,922130.980884] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 98 values
%   x6   K labels {k6_1,...,k6_24}, 24 levels, permuted embedding in [0,1]
%   x7   C [0,62.2353997127] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_94}, 94 levels, permuted embedding in [0,1]
%   x9   D sorted nonuniform grid [0,...,1], 26 values
%   x10  C [0,585595.928603] -> orig [0,1]
%
% Pareto front of this mixed problem: not given here. See PB.pareto_note.
% Front of the continuous problem: not compared with this problem.
%
% Usage:
%   PB = FES1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = FES1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = FES1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; ...
];
ub_orig = [ ...
    1; 1; 1; 1; 1; 1; 1; 1; ...
    1; 1; ...
];
lb_C_work = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; ...
];
ub_C_work = [ ...
    463.2584412556592; 1; 1; 922130.9808839431; 1; 1; 62.23539971269508; 1; ...
    1; 585595.9286034079; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55'};
K2_embed  = [ ...
    0.007421475745671823; 0.8718131171683238; 0.1036528585905691; 0.2639508358577549; 0.5470830675379204; 0.3066821026226881; 0.5788676368098038; 0.2249107280376229; ...
    0.0003670514685689213; 0.5163405494361215; 0.02705764328423417; 0.486630085827521; 0.128944191337008; 0.09219916035639383; 0.005126464772080319; 0.0009712834478342614; ...
    0.792000705576448; 0.1730577335000857; 0.07159933499747269; 0.1575110393485869; 0.2439753713764724; 1; 0.01746847434631686; 0.003309656994796795; ...
    0.01022517960708301; 0.4035888079617492; 0.4302645923825312; 0.3531980383583132; 0.4579415326240115; 0.2848491477360049; 0.9561302607202959; 0.05396882152247881; ...
    0.1158962570632324; 0.8313482498180842; 0.03278830920360267; 0.3294612769195329; 0.9134041934951614; 0.7166215029526835; 0.5; 0.6456022116492058; ...
    0.377903555740975; 0.6117041120956164; 0.04622468902698076; 0; 0.00193730926575; 0.06242123943132574; 6.954324895898558e-05; 0.7537614912817806; ...
    0.1428110974416723; 0.6805715220695827; 0.03917078382409254; 0.08151989633213079; 0.01356553727584964; 0.02195823460341114; 0.2067446365082601; ...
];
D3_vals = [ ...
    0; 0.001307049440739092; 0.0045514105075652; 0.009443006184210609; 0.01584893192461113; 0.02368307135172497; 0.03288245741149332; 0.04339787730454137; ...
    0.05518918645844859; 0.06822264178822267; 0.08246924442330589; 0.09790364224905335; 0.1145033672885453; 0.1322482852932456; 0.1511201861332983; 0.1711024711574641; ...
    0.192179909437029; 0.2143384442387733; 0.2375650369531478; 0.2618475394990583; 0.3135355182407378; 0.3409202836346225; 0.3693193992442987; 0.3987238835693844; ...
    0.4291252122289522; 0.4605152770279259; 0.4928863501483798; 0.5; 0.5262310526550318; 0.560542326657282; 0.5958134105899568; 0.6320378171695786; ...
    0.669209313658415; 0.7073219041291798; 0.746369813472316; 0.7863474729277848; 0.8272495069561094; 0.8690707212905057; 0.9118060920344373; 0.9554507556877125; ...
    1; ...
];
D5_vals = [ ...
    0; 0.0002653449815848747; 0.0009239848927460496; 0.001917031004304138; 0.003217502275428729; 0.004807916162791246; 0.006675489682612409; 0.008810232111560078; ...
    0.01120399367312417; 0.01384992416104099; 0.01674213649519384; 0.01987548392582413; 0.02324540521390279; 0.02684781289216154; 0.03067901010995291; 0.03473562716398171; ...
    0.03901457201321782; 0.04351299099084418; 0.04822823712001133; 0.05315784421064737; 0.05829950542668637; 0.06365105536233485; 0.06921045490963702; 0.07497577837300591; ...
    0.08094520241203895; 0.08711699648645989; 0.0934895145461607; 0.1000611877616532; 0.106830518130348; 0.1137960728251516; 0.1209564791761937; 0.1283104201957143; ...
    0.1358566305714559; 0.1435938930662078; 0.1515210352711143; 0.1596369266684737; 0.1679404759664196; 0.1764306286733764; 0.1851063648847467; 0.1939666972581019; ...
    0.203010669156349; 0.212237352941042; 0.2216458484002936; 0.2312352812976889; 0.241004802030262; 0.2509535843850219; 0.2610808243847427; 0.2713857392147901; ...
    0.2925255619908392; 0.3033590014558165; 0.314367177103642; 0.3255493982017655; 0.3369049900843202; 0.3484332934799456; 0.3601336638797563; 0.3720054709423649; ...
    0.384048097933159; 0.39626094119529; 0.4086434096500613; 0.4211949243246054; 0.433914917904929; 0.446802834312566; 0.4598581283032284; 0.4730802650859774; ...
    0.4864687199615635; 0.5; 0.5000229779786824; 0.5137425336070053; 0.5276268904259218; 0.5416755608280214; 0.5558880657364074; 0.5702639343350132; ...
    0.5848027038111432; 0.5995039191095222; 0.6143671326971888; 0.6293919043386123; 0.6445778008804566; 0.6599243960454588; 0.6754312702349177; 0.6910980103393286; ...
    0.7069242095567311; 0.7229094672183582; 0.7390533886212097; 0.7553555848671921; 0.7718156727084917; 0.7884332743988661; 0.8052080175505633; 0.8221395349965885; ...
    0.839227464658062; 0.8564714494164228; 0.8738711369902491; 0.8914261798164769; 0.9091362349358167; 0.9270009638821728; 0.9450200325758823; 0.9631931112206084; ...
    0.981519874203719; 1; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24'};
K6_embed  = [ ...
    0.0575557197941169; 0.2542829487984247; 0.07929926506234411; 0.8988094450902913; 0; 0.8038583011441165; 0.02566736012285106; 1; ...
    0.007532587841011927; 0.1354731389230348; 0.484095008732746; 0.03975723697922781; 0.6322106912057074; 0.5552738301358687; 0.3584860128066423; 0.7150315140247189; ...
    0.01502440122088677; 0.4185440302729585; 0.1052047179108271; 0.002846591729049642; 0.209839954818255; 0.0005393282802265025; 0.3037809103142612; 0.5; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48', 'k8_49', 'k8_50', ...
    'k8_51', 'k8_52', 'k8_53', 'k8_54', 'k8_55', 'k8_56', 'k8_57', 'k8_58', 'k8_59', 'k8_60', ...
    'k8_61', 'k8_62', 'k8_63', 'k8_64', 'k8_65', 'k8_66', 'k8_67', 'k8_68', 'k8_69', 'k8_70', ...
    'k8_71', 'k8_72', 'k8_73', 'k8_74', 'k8_75', 'k8_76', 'k8_77', 'k8_78', 'k8_79', 'k8_80', ...
    'k8_81', 'k8_82', 'k8_83', 'k8_84', 'k8_85', 'k8_86', 'k8_87', 'k8_88', 'k8_89', 'k8_90', ...
    'k8_91', 'k8_92', 'k8_93', 'k8_94'};
K8_embed  = [ ...
    0.1570237037229023; 0.6556438169165255; 0.1659309298981289; 0.2044654314016381; 0.0008977779484088813; 0.9243212683287452; 0.102510163289711; 0.2255116247116776; ...
    0.06100931072621989; 0.003679789248167767; 0.3220090725361949; 0.5778259617567548; 0.2960003252611464; 0.02211309673438185; 0.6967177776389419; 0.1943908337685761; ...
    0.00201315038978068; 0.6160182021868096; 0.899864127759724; 0.1094775478493146; 0.5231918382328621; 0.7832694897002576; 0.5056805148678312; 0.1484018176976033; ...
    0.3634398357175692; 0.4232850982554359; 1; 0.7392548274039731; 0.2364881294218178; 0.377903555740975; 0.09580854171833492; 0.005956393319284656; ...
    0.2834727900699295; 0.001390605441260009; 0.6759988273385513; 0.1751261323979728; 0.06618078813635868; 0.4716961309186761; 0.03873895520676977; 0.04694366128642796; ...
    0.4885159424404966; 0.01062547145956457; 0.4552190728883309; 0.94916183010678; 0.3493042939484407; 0.04272646318952068; 0.05608157458634824; 0.03497741661440321; ...
    0.8520932593630007; 0.5410518855815795; 1.886430994941199e-05; 0.124221274378811; 0.0002634704630996622; 0.2477701297123398; 0.08319062348127819; 0.5; ...
    0.2593600077683637; 0.1167136242908124; 0.07726821355279147; 0.03143803241788368; 0.01463958891832866; 0.007339659522025649; 0.01693239280139842; 0.5967438551074368; ...
    0.01253891462037421; 0.7178025036295156; 0.000525514740884905; 0.8287760769649146; 0.2712601184413682; 0.8757886985699344; 0.07159933499747269; 0.008894160638061461; ...
    0.8058354062066619; 0.1320033347187065; 0.2148382052003143; 0.9743875115619814; 0.3926975955720345; 0.4078240761367908; 0.002773683431301599; 0.02811688669806416; ...
    0.01942204409173764; 0.004738500420171913; 0.3354947677090535; 0.3088450016353139; 0.4390827431427035; 0.08936970499903688; 0.6356508965640016; 9.956642483808373e-05; ...
    0.7610765576079033; 0.02500995515847008; 0; 0.05139418191939431; 0.5592626133550134; 0.1400625985961234; ...
];
D9_vals = [ ...
    0; 0.003045846301945405; 0.01060625285548796; 0.0220052467557475; 0.03693311759122467; 0.05518918645844859; 0.07662671983474477; 0.1011310360421965; ...
    0.1286085852932905; 0.158980735328652; 0.192179909437029; 0.2281470290233578; 0.3081811124690731; 0.3521587215730191; 0.3987238835693844; 0.4478411054871667; ...
    0.4994776306091678; 0.5; 0.55360307477436; 0.6101891290399273; 0.669209313658415; 0.7306387723344867; 0.7944540985224853; 0.8606331875165024; ...
    0.9291551095269887; 1; ...
];
ProblemData = { ...
    [0; 463.2584412556592]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 922130.9808839431]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 62.23539971269508]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [0; 585595.9286034079]; ... % x10 C
};
x_anchor = {231.6292206278296, 'k2_39', 0.5, 461065.4904419716, 0.5, 'k6_24', 31.11769985634754, 'k8_56', 0.5, 292797.964301704};
anchors_set = [ ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1];

PB = struct();
PB.name = 'FES1_mix';
PB.problem = 'FES1';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 10; PB.n = 10; PB.nobj = 2; PB.m = 2;
PB.var_types = var_types;
PB.type_counts = struct('C', 4, 'D', 3, 'K', 3);
PB.ProblemData = ProblemData;
PB.strategy = 'sobol_digit_oscillatory'; PB.kappa = 1000000;
PB.lb_orig = lb_orig; PB.ub_orig = ub_orig;
PB.lb_C_work = lb_C_work; PB.ub_C_work = ub_C_work;
PB.x_anchor = x_anchor;
PB.anchors_set = anchors_set;
PB.K2_labels = K2_labels; PB.K2_embed = K2_embed;
PB.D3_vals = D3_vals;
PB.D5_vals = D5_vals;
PB.K6_labels = K6_labels; PB.K6_embed = K6_embed;
PB.K8_labels = K8_labels; PB.K8_embed = K8_embed;
PB.D9_vals = D9_vals;
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.pf_expression = '';
PB.ps_expression = '';
PB.ideal_point = [];
PB.nadir_point = [];
PB.reference_point_default = [];
PB.continuous_front = 'not determined';
PB.pareto_note = 'FES1_mix: Pareto front of the mixed problem not given here.';
PB.core = @(xh) FES1_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 10
    error('FES1_mix: input must be a cell array with exactly 10 entries.');
end
xh = zeros(10,1);
tmp = check_C(xr{1}, PB.lb_C_work(1), PB.ub_C_work(1), 'x1');
xh(1) = map_C_to_orig(tmp, PB.lb_C_work(1), PB.ub_C_work(1), PB.lb_orig(1), PB.ub_orig(1));
xh(2) = check_K(xr{2}, PB.K2_labels, PB.K2_embed, 'x2');
xh(3) = check_D(xr{3}, PB.D3_vals, 'x3');
tmp = check_C(xr{4}, PB.lb_C_work(4), PB.ub_C_work(4), 'x4');
xh(4) = map_C_to_orig(tmp, PB.lb_C_work(4), PB.ub_C_work(4), PB.lb_orig(4), PB.ub_orig(4));
xh(5) = check_D(xr{5}, PB.D5_vals, 'x5');
xh(6) = check_K(xr{6}, PB.K6_labels, PB.K6_embed, 'x6');
tmp = check_C(xr{7}, PB.lb_C_work(7), PB.ub_C_work(7), 'x7');
xh(7) = map_C_to_orig(tmp, PB.lb_C_work(7), PB.ub_C_work(7), PB.lb_orig(7), PB.ub_orig(7));
xh(8) = check_K(xr{8}, PB.K8_labels, PB.K8_embed, 'x8');
xh(9) = check_D(xr{9}, PB.D9_vals, 'x9');
tmp = check_C(xr{10}, PB.lb_C_work(10), PB.ub_C_work(10), 'x10');
xh(10) = map_C_to_orig(tmp, PB.lb_C_work(10), PB.ub_C_work(10), PB.lb_orig(10), PB.ub_orig(10));
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 10, error('FES1_mix: the point must have 10 numbers.'); end
xr = cell(1, 10);
t = (xo(1) - PB.lb_orig(1))/(PB.ub_orig(1) - PB.lb_orig(1)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{1} = PB.lb_C_work(1) + t*(PB.ub_C_work(1) - PB.lb_C_work(1)); if t == 1, xr{1} = PB.ub_C_work(1); end
xr{2} = PB.K2_labels{level_of(xo(2), PB.K2_embed, 'x2')};
xr{3} = PB.D3_vals(level_of(xo(3), PB.D3_vals, 'x3'));
t = (xo(4) - PB.lb_orig(4))/(PB.ub_orig(4) - PB.lb_orig(4)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{4} = PB.lb_C_work(4) + t*(PB.ub_C_work(4) - PB.lb_C_work(4)); if t == 1, xr{4} = PB.ub_C_work(4); end
xr{5} = PB.D5_vals(level_of(xo(5), PB.D5_vals, 'x5'));
xr{6} = PB.K6_labels{level_of(xo(6), PB.K6_embed, 'x6')};
t = (xo(7) - PB.lb_orig(7))/(PB.ub_orig(7) - PB.lb_orig(7)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{7} = PB.lb_C_work(7) + t*(PB.ub_C_work(7) - PB.lb_C_work(7)); if t == 1, xr{7} = PB.ub_C_work(7); end
xr{8} = PB.K8_labels{level_of(xo(8), PB.K8_embed, 'x8')};
xr{9} = PB.D9_vals(level_of(xo(9), PB.D9_vals, 'x9'));
t = (xo(10) - PB.lb_orig(10))/(PB.ub_orig(10) - PB.lb_orig(10)); if abs(t - 0.5) < 0.5 + 1e-12, t = max(0, min(1, t)); end
xr{10} = PB.lb_C_work(10) + t*(PB.ub_C_work(10) - PB.lb_C_work(10)); if t == 1, xr{10} = PB.ub_C_work(10); end
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('FES1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('FES1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('FES1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('FES1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('FES1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('FES1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('FES1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = FES1_orig(x)
%###############################################################################
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example FES1, see the previous cited paper for the original reference.
%
%   In the above paper the number of variables was left undefined. 
%   We selected n=10 as default.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%
%   MATLAB version by J. F. A. Madeira
%   November 7, 2025
%
%###############################################################################
%
% Problem characteristics:
% - Number of variables: 10 (default)
% - Number of objectives: 2
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1]
%
%
M = 2; % Number of objectives (fixed)
% Check dimension
n = length(x);
if n ~= 10
    error('FES1 requires exactly 10 variables, %d provided', n);
end
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% Objective functions
sum1 = 0;
sum2 = 0;
for i = 1:n
    sum1 = sum1 + abs(x(i) - exp((i/n)^2)/3)^0.5;
    sum2 = sum2 + (x(i) - 0.5*cos(10*pi*i/n) - 0.5)^2;
end
f(1) = sum1;
f(2) = sum2;
end

