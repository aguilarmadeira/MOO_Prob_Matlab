function varargout = WFG6_mix(varargin)
%WFG6_MIX  Self-contained mixed-variable MOO adaptation of WFG6.
%
% Source: WFG6, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1264441.43153] -> orig [0,2]
%   x2   K labels {k2_1,...,k2_49}, 49 levels, permuted embedding in [0,4]
%   x3   D sorted nonuniform grid [0,...,6], 89 values
%   x4   C [0,2156.62352767] -> orig [0,8]
%   x5   D sorted nonuniform grid [0,...,10], 90 values
%   x6   K labels {k6_1,...,k6_114}, 114 levels, permuted embedding in [0,12]
%   x7   C [0,11307.7926294] -> orig [0,14]
%   x8   K labels {k8_1,...,k8_24}, 24 levels, permuted embedding in [0,16]
%
% Pareto front of this mixed problem: KNOWN (concave). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = WFG6_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = WFG6_mix(xcell)              % also valid; PB is memoized persistently
%   PD = WFG6_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [2; 4; 6; 8; 10; 12; 14; 16];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [1264441.431529441; 4; 6; 2156.623527668035; 10; 12; 11307.79262944182; 16];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49'};
K2_embed  = [ ...
    0.07198848671762881; 0.4326031365359628; 1.294708600523432; 0.01756341778176374; 0.00194783879417743; 1.193537906295315; 0.05426214910339855; 0.4892749837862268; ...
    1.748358231245165; 3.611601441258362; 0.1739983248432909; 2.582408846596823; 0; 1.097135573517763; 0.3312519419116392; 0.1165261683298301; ...
    1.627475567111668; 1.005435130370552; 0.2863973399898908; 0.0927002748129863; 0.2453014093271075; 0.207868320561095; 0.3799575108339225; 0.1435872943746294; ...
    3.802908539326198; 0.8358667359391762; 4; 2.283293043537477; 0.01028075479130982; 3.426029157055244; 0.00515432777645662; 0.615028803693059; ...
    3.246141487304723; 2; 0.03938368214089322; 1.40071276609742; 0.02720470510300389; 2.903215798979589; 0.6842705170185162; 2.1417321666324; ...
    0.000369046441153296; 1.5116142229639; 2.005427765211754; 2.740073911486658; 1.874322540716139; 0.9183686643678168; 2.430166772490733; 0.5500565353335106; ...
    3.071887558625116; ...
];
D3_vals = [ ...
    0; 0.001897066000047946; 0.006605967499806657; 0.0137056835127665; 0.0230033149122903; 0.03437387143722853; 0.0477259620095891; 0.06298815862860078; ...
    0.08010219501828982; 0.09901909609226661; 0.1196967725693914; 0.1420984281103498; 0.1661914524451888; 0.1919466225031173; 0.2193375079004561; 0.2483400171713959; ...
    0.2789320439777128; 0.3110931862214968; 0.3448045195207831; 0.3800484120164456; 0.416808371140047; 0.4550689154693174; 0.4948154665398353; 0.5360342567212406; ...
    0.5787122501646407; 0.6228370744893712; 0.6683969613715092; 0.7153806945707322; 0.7637775642188407; 0.8135773264154347; 0.8647701673501116; 0.9173466713079534; ...
    0.9712977920245485; 1.026614826944785; 1.08328939401084; 1.141313410662865; 1.200679074783468; 1.261378847356446; 1.323405436642857; 1.386751783704784; ...
    1.451411049130032; 1.517376600830266; 1.584642002801482; 1.65320100474956; 1.79417567908556; 1.866579696538781; 1.940253988174931; 2.015193101468782; ...
    2.091391721385288; 2.168844664153728; 2.247546871443696; 2.32749340490954; 2.408679441073274; 2.491100266518893; 2.574751273373713; 2.659627955054614; ...
    2.745725902259195; 2.833040799183645; 2.921568419950797; 3; 3.011304625233293; 3.102245359058107; 3.194386645779853; 3.287724587211368; ...
    3.382255359901009; 3.477975212546975; 3.574880463539741; 3.672967498624415; 3.772232768675416; 3.872672787576539; 3.974284130199913; 4.077063430477912; ...
    4.18100737956247; 4.286112724066673; 4.392376264383881; 4.499794853079939; 4.60836539335437; 4.718084837566709; 4.828950185824421; 4.940958484629043; ...
    5.05410682557747; 5.168392344115452; 5.283812218340584; 5.400363667852247; 5.518043952646115; 5.636850372050979; 5.756780263705791; 5.877831002574951; ...
    6; ...
];
D5_vals = [ ...
    0; 0.003098118235764588; 0.01078827430121143; 0.02238289443985964; 0.03756695307965082; 0.05613632732377984; 0.07794176545126999; 0.1028666176503973; ...
    0.1308157286592364; 0.1617091167543058; 0.1954780454923686; 0.2320624223885893; 0.2714089912715899; 0.3134700276402084; 0.3582023677596817; 0.4055666676063708; ...
    0.4555268250891646; 0.5080495213295526; 0.5631038507223186; 0.6206610184947523; 0.6806940904616274; 0.7431777837510521; 0.8080882901209983; 0.8754031255109841; ...
    0.9451010009404617; 1.017161710945755; 1.09156603655454; 1.168295660407971; 1.247333092108785; 1.328661602236587; 1.412265163755432; 1.498128399763258; ...
    1.586236536711469; 1.676575362366707; 1.769131187903073; 1.863890813607927; 1.960841497762124; 2.059970928319814; 2.161267197066211; 2.264718775976312; ...
    2.370314495534851; 2.47804352480932; 2.587895353094574; 2.699859772970209; 2.930086981370075; 3.0483307360991; 3.168648988821579; 3.291032834961799; ...
    3.415473594480685; 3.541962801708305; 3.670492195832604; 3.80105371198989; 3.933639472908039; 4.068241781058305; 4.204853111275828; 4.343466103812798; ...
    4.484073557791556; 4.626668425027967; 4.771243804198029; 4.917792935323138; 5; 5.066309194551519; 5.216786089215301; 5.36921725314444; ...
    5.52359644222025; 5.679917530152705; 5.838174504466961; 5.998361462685718; 6.160472608695047; 6.324502249282271; 6.490444790835408; 6.658294736194371; ...
    6.828046681644933; 6.999695314047052; 7.173235408089814; 7.348661823665729; 7.525969503357701; 7.705153470032354; 7.88620882453395; 8.069130743473405; ...
    8.25391447710733; 8.44055534730235; 8.629048745580267; 8.819390131239885; 9.011575029551615; 9.205599030021185; 9.401457784719046; 9.599147006672233; ...
    9.798662468315664; 10; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49', 'k6_50', ...
    'k6_51', 'k6_52', 'k6_53', 'k6_54', 'k6_55', 'k6_56', 'k6_57', 'k6_58', 'k6_59', 'k6_60', ...
    'k6_61', 'k6_62', 'k6_63', 'k6_64', 'k6_65', 'k6_66', 'k6_67', 'k6_68', 'k6_69', 'k6_70', ...
    'k6_71', 'k6_72', 'k6_73', 'k6_74', 'k6_75', 'k6_76', 'k6_77', 'k6_78', 'k6_79', 'k6_80', ...
    'k6_81', 'k6_82', 'k6_83', 'k6_84', 'k6_85', 'k6_86', 'k6_87', 'k6_88', 'k6_89', 'k6_90', ...
    'k6_91', 'k6_92', 'k6_93', 'k6_94', 'k6_95', 'k6_96', 'k6_97', 'k6_98', 'k6_99', 'k6_100', ...
    'k6_101', 'k6_102', 'k6_103', 'k6_104', 'k6_105', 'k6_106', 'k6_107', 'k6_108', 'k6_109', 'k6_110', ...
    'k6_111', 'k6_112', 'k6_113', 'k6_114'};
K6_embed  = [ ...
    5.722428874033909; 0.3212543392606015; 0.1460316505512152; 2.732653619526963; 4.779370758358529; 0.1273123084722903; 8.736097024291935; 0.6254987374127027; ...
    1.695590568097932; 11.49656583843745; 8.525808297984412; 1.38807130945395; 2.952638650082849; 10.52722846277824; 0.9925147299731318; 2.13139251588252; ...
    5.082741242922522; 0.00395127230882272; 1.862949174055991; 1.247611603396058; 11.00567228571901; 2.322162648806064; 0.8231464687867841; 6.765953327460771; ...
    2.626370445303318; 1.537347165273381; 2.522538536543214; 3.301402128778074; 9.607321428715746; 0.4587205292223574; 4.631755257583894; 4.344593109155739; ...
    0.006750267634826645; 0.6719583926717841; 6; 6.949843168725039; 0.5383454500805263; 3.546617659362632; 0.0007486261121595482; 6.406770806440439; ...
    3.422728949758523; 0.01045576906805033; 0.001980997799006358; 0.2629903349046417; 8.318502355540339; 5.889294446406709; 1.778121381669035; 0.06687395786503758; ...
    4.48683412034401; 12; 0.0001418381250403123; 0.0447852936405083; 0.02766782399691677; 0.7707596725022052; 1.180639407572722; 0.02085494027643783; ...
    4.929694748183064; 0.166265301410484; 9.384980917706883; 3.802141519653555; 3.066372555405509; 5.558354317076288; 9.165671305896847; 0.07989144334118445; ...
    10.29264652595218; 1.61533861001835; 5.397057275727494; 0.9340024997075471; 8.114166984730041; 10.764899876925; 2.03956713503512; 0.03562812617595197; ...
    3.933806726583005; 3.673083484838576; 0.3864257118853602; 0.4216695659670293; 2.421141468571316; 7.714358728937146; 11.24955714267651; 7.326284294165508; ...
    7.136615900777946; 1.316749053185708; 6.058964436757156; 10.06114248435292; 7.518861035504431; 6.231452152249719; 1.950091856577676; 0.2114069638337675; ...
    0.5809689601651191; 0.01513659802433251; 0.1100730346938238; 0.8775535219926931; 0.2912728208603328; 0.4976041492174413; 0.2363781969797508; 6.584933521012616; ...
    0.3529628657104411; 0; 1.461597665681766; 2.841404320439394; 0.1880463773407338; 0.7203711111944892; 4.06809394068554; 3.182621832182462; ...
    0.05518587999402774; 8.949380672148505; 4.205017872169392; 0.09427835656664851; 7.912789897546261; 1.115812644684541; 11.74670970167775; 5.238524151032681; ...
    1.05311121511589; 9.832704690138838; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24'};
K8_embed  = [ ...
    10.11537105929132; 5.735776204906276; 8.8843812821739; 0.636115791667645; 0.008629252483624041; 11.4405042243955; 1.683275486573234; 4.068527180774796; ...
    1.268788240997506; 14.38095112144466; 0.9208915167058704; 0; 2.167570222768557; 0.1205214054561908; 16; 7.745520139723935; ...
    6.696704484367336; 3.357439277092079; 0.04554546766479427; 12.86173281830586; 4.86049456502818; 8; 0.2403904195341884; 0.410677761965617; ...
];
ProblemData = { ...
    [0; 1264441.431529441]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 2156.623527668035]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 11307.79262944182]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {632220.7157647203, 'k2_34', 3, 1078.311763834018, 5, 'k6_35', 5653.89631472091, 'k8_22'};
anchors_set = [ ...
    1 0 2; ...
    2 0 4; ...
    3 0 6; ...
    4 0 8; ...
    5 0 10; ...
    6 0 12; ...
    7 0 14; ...
    8 0 16];

PB = struct();
PB.name = 'WFG6_mix';
PB.problem = 'WFG6';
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
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'concave';
PB.pf_expression = '((f1-d)/2)^2 + ((f2-d)/4)^2 + ((f3-d)/6)^2 = 1, f_i >= d, d = 0.01010828767962725';
PB.ps_expression = 'x5 = 3.541962801708305, x6 = 4.205017872169392, x7 = 4.958747922391627 or 4.868366503327585, x8 = 5.735776204906276; x1 to x4 any of their values';
PB.ideal_point = [0.01010828767962725;0.01010828767962725;0.01010828767962725];
PB.nadir_point = [2.010108287679627;4.010108287679627;6.010108287679627];
PB.reference_point_default = [2.2;4.4;6.6];
PB.continuous_front = 'none';
PB.pareto_note = 'WFG6_mix: The distance variables cannot reach the optimum of the continuous problem with the values of x5, x6 and x8, and the smallest distance is d (rounded), whatever the position variables; the position variables still give the whole surface, so the front is the continuous one moved by (d,d,d).';
PB.core = @(xh) WFG6_orig(xh);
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
    error('WFG6_mix: input must be a cell array with exactly 8 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 8, error('WFG6_mix: the point must have 8 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('WFG6_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('WFG6_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('WFG6_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('WFG6_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('WFG6_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('WFG6_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('WFG6_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = WFG6_orig(z)
% WFG6 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG6.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
%   Input: z is a n-dimensional vector where n = k+l (k=4, l=4)
%
%   Problem characteristics:
%   n = 8 (k=4 position-related, l=4 distance-related); M = 3 objectives.
%   Variable z_i has bound [0, 2*i] (z_i in [0, zmax_i], zmax_i = 2*i).
%   Bounds: x1 in [0,2], x2 in [0,4], x3 in [0,6], x4 in [0,8], x5 in [0,10], x6 in [0,12], x7 in [0,14], x8 in [0,16]
%
%   Output: f is a M-dimensional vector (M=3) with the function values
% Parameters
M = 3;      % number of objectives
k = 4;      % number of position-related variables
l = 4;      % number of distance-related variables
n = k + l;  % total number of variables
% Parameters S
S = zeros(M, 1);
for m = 1:M
    S(m) = 2*m;
end
% Parameters A
A = ones(M-1, 1);
% Parameters zmax
zmax = zeros(n, 1);
for i = 1:n
    zmax(i) = 2*i;
end
% Transform z into [0,1] set
y = zeros(n, 1);
for i = 1:n
    y(i) = z(i)/zmax(i);
end
% First level mapping
t1 = zeros(n, 1);
for i = 1:n
    if i <= k
        t1(i) = y(i);
    else
        t1(i) = abs(y(i)-0.35)/abs(floor(0.35-y(i))+0.35);
    end
end
% Second level mapping
t2 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        % For position-related variables
        k_per_group = k/(M-1);
        start_idx = floor((i-1)*k_per_group) + 1;
        end_idx = floor(i*k_per_group);
        num_vars = end_idx - start_idx + 1;
        
        sum_val = 0;
        for ii = start_idx:end_idx
            inner_sum = 0;
            for jj = 0:(k_per_group-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = start_idx + mod(ii + jj - start_idx + 1, num_vars);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = (num_vars / k_per_group) * ceil(k_per_group/2) * (1 + 2*k_per_group - 2*ceil(k_per_group/2));
        t2(i) = sum_val / divisor;
    else
        % For distance-related variables
        sum_val = 0;
        for ii = k+1:n
            inner_sum = 0;
            for jj = 0:(l-2)
                % Index calculation with modulo for cyclic pairs
                idx1 = ii;
                idx2 = k + 1 + mod(ii + jj - (k+1) + 1, n-k);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = ((n-k) / l) * ceil(l/2) * (1 + 2*l - 2*ceil(l/2));
        t2(i) = sum_val / divisor;
    end
end
% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t2(M), A(i))*(t2(i)-0.5)+0.5;
    else
        x(i) = t2(M);
    end
end
% Define objective function h
h = zeros(M, 1);
% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * sin(x(i)*pi/2);
end
% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * sin(x(i)*pi/2);
    end
    h(m) = h(m) * cos(x(M-m+1)*pi/2);
end
% Compute h[M]
h(M) = cos(x(1)*pi/2);
% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end
end

