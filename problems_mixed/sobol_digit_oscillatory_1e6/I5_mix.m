function varargout = I5_mix(varargin)
%I5_MIX  Self-contained mixed-variable MOO adaptation of I5.
%
% Source: I5, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,975.797039828] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_101}, 101 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 124 values
%   x4   C [0,266.192160293] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 99 values
%   x6   K labels {k6_1,...,k6_49}, 49 levels, permuted embedding in [0,1]
%   x7   C [0,538.649376379] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_21}, 21 levels, permuted embedding in [0,1]
%
% Pareto front of this mixed problem: not given here. See PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = I5_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = I5_mix(xcell)              % also valid; PB is memoized persistently
%   PD = I5_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [1; 1; 1; 1; 1; 1; 1; 1];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [975.7970398276256; 1; 1; 266.1921602934975; 1; 1; 538.6493763785929; 1];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73', 'k2_74', 'k2_75', 'k2_76', 'k2_77', 'k2_78', 'k2_79', 'k2_80', ...
    'k2_81', 'k2_82', 'k2_83', 'k2_84', 'k2_85', 'k2_86', 'k2_87', 'k2_88', 'k2_89', 'k2_90', ...
    'k2_91', 'k2_92', 'k2_93', 'k2_94', 'k2_95', 'k2_96', 'k2_97', 'k2_98', 'k2_99', 'k2_100', ...
    'k2_101'};
K2_embed  = [ ...
    8.365116420730189e-05; 0.03254670144569972; 0.0698929635834272; 0.163318303157047; 0.1471329806411724; 0.09805745829135862; 0; 0.5013569413029385; ...
    1; 0.4854629910510578; 0.3556248134675; 0.861999171958917; 0.4248496805467504; 0.4104287904826343; 0.9295059245192765; 0.5853504664669779; ...
    0.07508434575400234; 0.001691357042330241; 0.02362252446045681; 0.1394075913296177; 0.6394217749439088; 0.0007542720420681457; 0.4395618949169813; 0.6580672632168687; ...
    0.001168323200351715; 0.1109031749048234; 0.396297552790453; 0.8841717865652724; 0.7560247547092496; 0.014225823343117; 0.1319241465777634; 0.05560207655106707; ...
    0.818635899237781; 0.9761677756629201; 0.238160895593106; 0.002330322179873383; 0.02101222243523014; 0.1043650431156951; 0.0004415134916675889; 0.329926590258005; ...
    0.3824542809325842; 0.469866913277685; 0.2179024368296887; 0.2818673860185255; 0.7357976783249014; 0.01229951420396986; 0.6962998201252866; 0.7974424334175336; ...
    0.2705373206557394; 0.7765725275664881; 0.1986865289128613; 0.1551024993018552; 0.5508419999972556; 0.01857841425026433; 0.5679433503974856; 0.01053462357010396; ...
    0.1804972510606759; 0.5340448611413389; 0.7158898521748038; 0.03589682359365735; 0.9066735768635092; 0.04711717842993464; 0.005004289713575964; 0.06015449222714583; ...
    0.3053455562608141; 0.2486859586863869; 0.5; 0.8401543426243996; 0.1246804315919958; 0.317497313448982; 0.02938642846237368; 0.2934695194581322; ...
    0.02641279945945162; 0.06491722516320722; 0.003091590916790723; 1.584893192461114e-05; 0.3426351685931084; 0.03943992088848136; 0.04317904512520752; 0.1176742004497912; ...
    0.4545670912564836; 0.1717825201086575; 0.2081651504504331; 0.2594774693217487; 0.05125723734715498; 0.007472467684066337; 0.003981071705534973; 0.6030648905710039; ...
    0.01631751468631594; 0.08612435885098703; 0.08049396238517001; 0.09197803724547218; 0.6770261159650239; 0.0002213558537264427; 0.2279003664893244; 0.6210881535494988; ...
    0.008927035989184791; 0.5175503677029233; 0.9526702025892922; 0.006166446820814373; 0.368897273422776; ...
];
D3_vals = [ ...
    0; 0.0001730496795484818; 0.0006025939840365786; 0.001250227530205702; 0.002098354128967596; 0.00313557221356704; 0.004353545122675583; 0.005745757219702856; ...
    0.007306893475869956; 0.009032486401376646; 0.01091869662710585; 0.01296216760419381; 0.01515992463552129; 0.01750930200306071; 0.02000788873670038; 0.02265348722157711; ...
    0.02544408092545346; 0.02837780877628169; 0.03145294449873209; 0.03466787972094441; 0.03802110999674595; 0.04151122311635454; 0.04513688923747877; 0.04889685248181925; ...
    0.0527899237239194; 0.05681497435965618; 0.06097093088674581; 0.06525677016377224; 0.06967151524040276; 0.07421423167172006; 0.07888402424546201; 0.08368003406349364; ...
    0.08860143592882271; 0.09364743599749566; 0.09881726966120688; 0.1041101996317482; 0.1095255142027718; 0.1150625256679259; 0.1207205688774017; 0.1264989999174164; ...
    0.1323971948992443; 0.1384145488461686; 0.1445504746682141; 0.1508044022157948; 0.1571757774044876; 0.1636640614040781; 0.1702687298858209; 0.1769892723225495; ...
    0.1838251913368698; 0.1907760020931928; 0.1978412317298142; 0.2050204188276499; 0.2123131129125825; 0.2197188739886813; 0.2272372720998305; 0.2348678869175377; ...
    0.2426103073529085; 0.2504641311909607; 0.2584289647456198; 0.2665044225338876; 0.2746901269678083; 0.291390803162453; 0.2999050566749984; 0.3085281198267282; ...
    0.3172596504252385; 0.3260993126354303; 0.3350467767662694; 0.3441017190677946; 0.3532638215377368; 0.3625327717371613; 0.3719082626145876; 0.3813899923380825; ...
    0.39097766413486; 0.4006709861379507; 0.4104696712395408; 0.4203734369506025; 0.4303820052664666; 0.4404951025380128; 0.4507124593481716; 0.4610338103934556; ...
    0.4714588943702546; 0.4819874538656438; 0.4926192352524772; 0.5; 0.5033539885885437; 0.5141914675195849; 0.5251314291859818; 0.5361736341329292; ...
    0.5473178462239316; 0.5585638325574579; 0.5699113633866068; 0.581360212041643; 0.5929101548552681; 0.6045609710905038; 0.6163124428710663; 0.6281643551141222; ...
    0.6401164954653193; 0.6521686542359917; 0.6643206243424462; 0.6765722012472382; 0.688923182902355; 0.7013733696942244; 0.7139225643904715; 0.7265705720883551; ...
    0.7393172001648092; 0.7521622582280305; 0.7651055580705465; 0.7781469136237043; 0.7912861409135283; 0.8045230580178884; 0.8178574850249314; 0.8312892439927275; ...
    0.8448181589100812; 0.8584440556584699; 0.8721667619750607; 0.8859861074167712; 0.8999019233253343; 0.913914042793327; 0.9280223006311366; 0.9422265333348206; ...
    0.9565265790548375; 0.9709222775656131; 0.9854134702359135; 1; ...
];
D5_vals = [ ...
    0; 0.0002604912044086675; 0.0009070830589266053; 0.001881964046266355; 0.003158646671619711; 0.004719968188057798; 0.006553379442320915; 0.008649072464655282; ...
    0.01099904655692787; 0.01359657681908812; 0.01643588385941401; 0.01951191507417663; 0.02282019266002285; 0.02635670391897234; 0.03011781962437861; 0.03410023171266111; ...
    0.0383009047034154; 0.04271703713003105; 0.04734603043502474; 0.05218546354067985; 0.05723307180833016; 0.0624867294424931; 0.06794443463524241; 0.07360429691644459; ...
    0.07946452629883588; 0.08552342389774882; 0.09177937377316214; 0.09823083579312968; 0.1048763393570154; 0.1117144778474676; 0.1187439037039419; 0.1259633240294494; ...
    0.1333714966572378; 0.1409672266161978; 0.1487493629435599; 0.1567167958014218; 0.1648684538601849; 0.1732033019173782; 0.1817203387248328; 0.1904185950009107; ...
    0.1992971316076374; 0.2083550378752327; 0.2175914300587795; 0.2270054499136815; 0.2365962633781879; 0.2463630593526659; 0.256305048566504; 0.2664214625245692; ...
    0.276711552526045; 0.2978098593967938; 0.3086166698957781; 0.3195943421487674; 0.3307422138311032; 0.3420596377310325; 0.3535459811292374; 0.3652006252147411; ...
    0.3770229645344423; 0.3890124064737812; 0.4011683707662658; 0.4134902890297895; 0.4259776043278524; 0.4386297707539575; 0.4514462530376032; 0.464426526170422; ...
    0.4775700750511343; 0.4908763941480936; 0.5; 0.5043449871782971; 0.5179753668018229; 0.5317670543307341; 0.5457195794515658; 0.5598324799605726; ...
    0.57410530151098; 0.588537597371533; 0.6031289281956891; 0.6178788618008501; 0.6327869729570627; 0.6478528431846666; 0.6630760605603971; 0.6784562195314845; ...
    0.6939929207373221; 0.7096857708383074; 0.7255343823514764; 0.7415383734925867; 0.7576973680243188; 0.7740109951102885; 0.7904788891745821; 0.8071006897665436; ...
    0.8238760414305585; 0.8408045935805953; 0.8578860003792792; 0.8751199206212834; 0.8925060176208421; 0.9100439591031917; 0.9277334170997639; 0.9455740678469646; ...
    0.9635655916883741; 0.9817076729802231; 1; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49'};
K6_embed  = [ ...
    0.0828129854779098; 0.7679718896562789; 0.1375141338333777; 0.4685806351790346; 9.2261610288324e-05; 0.856507289263811; 0.04349958121082274; 0.9029003603145904; ...
    0.009845920535223304; 0.1081507841339907; 0.5354330416580999; 0.03589682359365735; 0.1537572009232648; 0.6075416931226831; 0.3236771501308581; 0.9507271348315496; ...
    0.002570188697827454; 0.0179971216794072; 0.004390854445440935; 1; 0.09498937770848064; 0.7258039497448974; 0.6850184778716646; 0.02317506870324658; ...
    0.6456022116492058; 0; 0.2513587825926381; 0.171067629254629; 0.4370895578112912; 0.006801176275750971; 0.3501781915243551; 0.5; ...
    0.2295921660919542; 0.5708232608843693; 0.1223187459465567; 0.02913154208245754; 0.377903555740975; 0.01356553727584964; 0.2742838933794407; 0.0004869596985443575; ...
    0.8115353718261809; 0.06132535233177686; 0.07159933499747269; 0.05196708014027375; 0.5013569413029385; 0.2983844765738288; 0.208966683984794; 0.4068688917779169; ...
    0.001288581944114155; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21'};
K8_embed  = [ ...
    0.01053462357010396; 0.238160895593106; 0.08049396238517001; 1; 0.003981071705534973; 0.2934695194581322; 0.8841717865652724; 0.4248496805467504; ...
    0.5853504664669779; 0.5013569413029385; 0.3556248134675; 0; 0.7765725275664881; 0.6770261159650239; 0.05560207655106707; 0.5; ...
    0.02101222243523014; 0.1109031749048234; 0.0007542720420681457; 0.03589682359365735; 0.1471329806411724; ...
];
ProblemData = { ...
    [0; 975.7970398276256]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 266.1921602934975]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 538.6493763785929]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {487.8985199138128, 'k2_67', 0.5, 133.0960801467487, 0.5, 'k6_32', 269.3246881892965, 'k8_16'};
anchors_set = [ ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1; ...
    0.5 0 1];

PB = struct();
PB.name = 'I5_mix';
PB.problem = 'I5';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 8; PB.n = 8; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 3, 'D', 2, 'K', 3);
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
PB.pareto_front_known = false;
PB.pareto_set_known = false;
PB.pf_type = 'unknown';
PB.pf_expression = '';
PB.ps_expression = '';
PB.ideal_point = [];
PB.nadir_point = [];
PB.reference_point_default = [];
PB.continuous_front = 'none';
PB.pareto_note = 'I5_mix: Pareto front of the mixed problem not given here: the smallest distance depends on the values of the position variables. No point of the continuous front is reached, because the values of x5 and x6 do not allow distance zero, so that front does not serve as a reference for this problem.';
PB.core = @(xh) I5_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 8
    error('I5_mix: input must be a cell array with exactly 8 entries.');
end
xh = zeros(8,1);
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
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 8, error('I5_mix: the point must have 8 numbers.'); end
xr = cell(1, 8);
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
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('I5_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('I5_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('I5_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('I5_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('I5_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('I5_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('I5_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = I5_orig(z)
%###############################################################################
%
%   As described by Huband et al. in "A Scalable Multi-objective Test Problem
%   Toolkit", in C. A. Coello Coello et al. (Eds.): EMO 2005, LNCS 3410, 
%   pp. 280–295, 2005, Springer-Verlag Berlin Heidelberg 2005.
%
%   Example I5.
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
% - Number of variables: 8 (k=4, l=4)
% - Number of objectives: 3
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1]
%
%
% Parameters
M = 3; % Number of objectives (fixed)
k = 4;
l = 4;
n = k + l;
% Check dimension
if length(z) ~= n
    error('I5 requires exactly %d variables, %d provided', n, length(z));
end
% Ensure z is a column vector
z = z(:);
% Constants
pi2 = pi/2;
S = ones(M, 1);
A = ones(M-1, 1);
% Transform z into [0,1] set
zmax = ones(n, 1);
y = z ./ zmax;
% First level mapping
w = ones(n, 1);
AA = 0.98/49.98;
BB = 0.02;
CC = 50;
t1 = zeros(n, 1);
% Calculate r_sum and t1
t1(1) = y(1);
for i = 2:n
    r_sum = sum(w(1:i-1) .* y(1:i-1)) / sum(w(1:i-1));
    t1(i) = y(i)^(BB + (CC-BB) * (AA - (1-2*r_sum) * abs(floor(0.5-r_sum) + AA)));
end
% Second level mapping
t2 = zeros(n, 1);
for i = 1:n
    if i <= k
        t2(i) = t1(i);
    else
        t2(i) = abs(t1(i) - 0.35) / abs(floor(0.35 - t1(i)) + 0.35);
    end
end
% Third level mapping
t3 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        % Complex calculation for position-related transformation
        j_start = round((i-1)*k/(M-1) + 1);
        j_end = round(i*k/(M-1));
        
        sum_val = 0;
        count = 0;
        for ii = j_start:j_end
            inner_sum = t2(ii);
            for jj = 0:(k/(M-1)-2)
                idx = j_start + mod(ii + jj - j_start + 1, j_end - j_start + 1);
                inner_sum = inner_sum + abs(t2(ii) - t2(idx));
            end
            sum_val = sum_val + inner_sum;
            count = count + 1;
        end
        
        denominator = count / (k/(M-1)) * ceil(k/(M-1)/2) * (1 + 2*k/(M-1) - 2*ceil(k/(M-1)/2));
        if denominator == 0
            t3(i) = sum_val;
        else
            t3(i) = sum_val / denominator;
        end
    else
        % For the last objective
        sum_val = 0;
        count = 0;
        for ii = (k+1):n
            inner_sum = t2(ii);
            for jj = 0:(l-2)
                idx = k + 1 + mod(ii + jj - (k+1) + 1, n - k);
                inner_sum = inner_sum + abs(t2(ii) - t2(idx));
            end
            sum_val = sum_val + inner_sum;
            count = count + 1;
        end
        
        denominator = (count/l) * ceil(l/2) * (1 + 2*l - 2*ceil(l/2));
        if denominator == 0
            t3(i) = sum_val;
        else
            t3(i) = sum_val / denominator;
        end
    end
end
% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t3(M), A(i)) * (t3(i) - 0.5) + 0.5;
    else
        x(i) = t3(M);
    end
end
% Define shape function h
h = zeros(M, 1);
for m = 1:M
    if m == 1
        h(m) = 1;
        for i = 1:M-1
            h(m) = h(m) * sin(x(i) * pi2);
        end
    elseif m <= M-1
        h(m) = 1;
        for i = 1:M-m
            h(m) = h(m) * sin(x(i) * pi2);
        end
        h(m) = h(m) * cos(x(M-m+1) * pi2);
    else
        h(m) = cos(x(1) * pi2);
    end
end
% Calculate objectives
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m) * h(m);
end
end

