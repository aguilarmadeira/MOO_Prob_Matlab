function varargout = WFG5_mix(varargin)
%WFG5_MIX  Self-contained mixed-variable MOO adaptation of WFG5.
%
% Source: WFG5, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,288674.430172] -> orig [0,2]
%   x2   K labels {k2_1,...,k2_73}, 73 levels, permuted embedding in [0,4]
%   x3   D sorted nonuniform grid [0,...,6], 89 values
%   x4   C [0,4304.62041364] -> orig [0,8]
%   x5   D sorted nonuniform grid [0,...,10], 45 values
%   x6   K labels {k6_1,...,k6_111}, 111 levels, permuted embedding in [0,12]
%   x7   C [0,5077408.94578] -> orig [0,14]
%   x8   K labels {k8_1,...,k8_71}, 71 levels, permuted embedding in [0,16]
%
% Pareto front of this mixed problem: KNOWN (concave). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = WFG5_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = WFG5_mix(xcell)              % also valid; PB is memoized persistently
%   PD = WFG5_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [2; 4; 6; 8; 10; 12; 14; 16];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [288674.4301724678; 4; 6; 4304.620413643246; 10; 12; 5077408.945776063; 16];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47', 'k2_48', 'k2_49', 'k2_50', ...
    'k2_51', 'k2_52', 'k2_53', 'k2_54', 'k2_55', 'k2_56', 'k2_57', 'k2_58', 'k2_59', 'k2_60', ...
    'k2_61', 'k2_62', 'k2_63', 'k2_64', 'k2_65', 'k2_66', 'k2_67', 'k2_68', 'k2_69', 'k2_70', ...
    'k2_71', 'k2_72', 'k2_73'};
K2_embed  = [ ...
    0.571244389766689; 2.903215798979589; 1.097135573517763; 0.3470547837456881; 1.03548367414389; 3.738499233390694; 3.015045965127122; 0.00194783879417743; ...
    0.6607107922965496; 0.207868320561095; 4; 0.4146114343622765; 2.095716123530171; 3.487252468673295; 2.582408846596823; 1.294708600523432; ...
    0.07855417746594263; 0.0007360952063298641; 0.04403565334871423; 0.8628645599514458; 3.365437474810857; 0.02720470510300389; 0.5293343348799919; 2.005427765211754; ...
    0.8093682012152061; 0.1082305731369367; 0.05426214910339855; 0.02050585908832128; 0.4510422187006384; 0.1634822635216389; 0.01488323351921588; 0.615028803693059; ...
    0.003885133791337046; 2.188332270151681; 2.480314932076642; 1.364837026570765; 0; 1.437132659169088; 1.160877231240894; 0.9759014855058897; ...
    3.129349399090954; 2.380615102672201; 0.0001394639623453831; 1.5116142229639; 0.3799575108339225; 0.1848987561079231; 1.588300205030308; 0.3158770116370173; ...
    0.7083131527420874; 2; 0.01028075479130982; 3.867960557390762; 3.246141487304723; 1.667208862745383; 2.686912995983044; 0.0927002748129863; ...
    0.06575458565125289; 0.1435872943746294; 2.283293043537477; 0.2863973399898908; 0.9183686643678168; 1.748358231245165; 2.793843369271431; 0.2324215717987252; ...
    0.006637278030692788; 1.917450172007635; 1.226728410490753; 0.2585882614700126; 0.4892749837862268; 0.03503176346999308; 0.1251812866945114; 3.611601441258362; ...
    1.831766130496046; ...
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
    0; 0.0110099458330111; 0.0383388581871505; 0.07954327001598184; 0.1335036583638164; 0.1994946209489857; 0.2769857540753147; 0.3655625131674269; ...
    0.4648867399628546; 0.574674199201305; 0.6946806185667451; 0.8246924442330589; 0.9645204169410679; 1.113994935619182; 1.272962607031401; 1.441283612250186; ...
    1.618829653374247; 1.805482323351401; 2.001131791305781; 2.205675727738095; 2.419018415216719; 2.641070004669137; 3.110966160897968; 3.358655169114637; ...
    3.614741106922881; 3.879155674849234; 4.15183377753149; 4.432713258424357; 4.721734665306075; 5; 5.018841042055488; 5.323977742966422; ...
    5.637092266501682; 5.958134105899568; 6.287054614459027; 6.623806883666521; 6.968345632604117; 7.320627107306468; 7.680608988923949; 8.048250309707367; ...
    8.423511375962452; 8.806353697234305; 9.196739921076858; 9.594633772842984; 10; ...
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
    'k6_111'};
K6_embed  = [ ...
    4.196225693180028; 0.03800483065146718; 6.647143961189348; 3.0309505887945; 0.0852208942925658; 9.777100936134604; 7.815010885759111; 7.413457878116818; ...
    0.8780574648551259; 2.080179866828473; 0.6672249186128049; 0.1358051416861375; 0.2805340671486067; 6.834157887480502; 6; 3.270926152752662; ...
    0.2521466692227617; 0.4893211600113367; 0.0001512999559802043; 0.9963085528026341; 0.007200568928231371; 8.873418482208297; 0.8221760157063306; 1.480667683375523; ...
    0.3107032397803701; 11.48301189857911; 5.75708772241687; 8.228973245183306; 11.73984591158816; 0.5742577524637836; 0.01614634016150918; 0.5307986541049391; ...
    10.73230779496356; 0.4122036524471626; 1.259398277744281; 0.2005906987687804; 4.33947102708897; 2.914945274594311; 0.04777286046641968; 0.05886725597544494; ...
    0.002113147503193218; 0.07133502983296301; 5.929144672893857; 7.612689968430164; 1.123362850742762; 3.783207762988062; 0.3765085447192604; 6.104164423317828; ...
    10.24821294584398; 0.0007985659552618807; 0.4497985767287247; 4.940733433865896; 2.582652566174112; 7.217300992367072; 10.0110403977812; 8.655452173079418; ...
    1.058724055411474; 1.808701138997386; 10.48863122211699; 0.177356636498769; 2.477071002196169; 4.055777277023311; 0.0295135073987462; 0.7167838351139688; ...
    4.634415083958125; 1.896737472365227; 5.587979065763998; 0.9360939395527932; 1.190247008517243; 5.098196166561005; 11.22948574340795; 1.330838098857881; ...
    5.258548067975078; 6.282161374049098; 9.318870330797857; 8.440641490707048; 7.024205597603734; 0.01115325938837377; 0.2255096386311286; 3.651054603855295; ...
    1.404587615123586; 1.559098884136896; 0.3426847850305704; 4.786144802080445; 3.149605211264721; 2.374051120991763; 1.639901531171863; 9.0945535258174; ...
    0.1174158590932426; 0.1557732259491998; 10.9792551604427; 2.801572092476289; 1.723095680512123; 2.690813696450683; 0.004214856380967858; 6.46314982171709; ...
    0.0222461453498348; 3.918109953933357; 8.020434163027545; 0.1005675391885348; 3.521634233497586; 5.421804088952674; 0.6197246196949164; 12; ...
    1.987224012922617; 0.768426101107583; 0; 3.394930262748368; 9.546381844523978; 2.175623921014047; 4.485528970256616; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48', 'k8_49', 'k8_50', ...
    'k8_51', 'k8_52', 'k8_53', 'k8_54', 'k8_55', 'k8_56', 'k8_57', 'k8_58', 'k8_59', 'k8_60', ...
    'k8_61', 'k8_62', 'k8_63', 'k8_64', 'k8_65', 'k8_66', 'k8_67', 'k8_68', 'k8_69', 'k8_70', ...
    'k8_71'};
K8_embed  = [ ...
    9.365607463471646; 0.06369714728855957; 0.1884634473872569; 4.176655602502952; 7.839578466719419; 6.469394817953905; 1.225721112608657; 8.206288362482058; ...
    1.626139205552015; 0.6145237879079107; 0.1164304857308428; 0.02840617099572545; 6.15062919936739; 13.39296526752095; 0.3361955589636823; 3.692881045932889; ...
    0.04399949455433437; 8.582814182975333; 0.08776081655514219; 8; 14.40337318141865; 0.01662756544288863; 2.444807305197019; 3.463927745064209; ...
    8.969229598068107; 9.772019844301456; 7.135307549530374; 0.2322307245378123; 3.930427081178828; 0; 1.106704034219557; 11.95706916537204; ...
    0.3967379165843946; 14.92471604659594; 0.0005968767834953661; 13.89281114009198; 6.797594888748007; 0.9947160388760665; 5.541083818703047; 2.632195500054704; ...
    10.6152325935435; 16; 11.49942938378983; 5.841218912147925; 7.482609986936224; 11.05217333643121; 15.45690381424103; 0.5357498991100816; ...
    3.24347599801045; 0.2814159652684617; 4.695512311330114; 0.003150334550315262; 2.265440977608133; 0.791328261165274; 4.43165499094562; 0.4632043668015955; ...
    0.008336345351761082; 12.90377031809131; 4.968313363276599; 1.351887982496238; 2.827704920286131; 10.1885380375507; 0.1499286693745091; 12.42516044106381; ...
    1.485322369558101; 2.093995277746661; 0.6996701224340908; 5.25014272907859; 1.774450798477175; 0.8896332248170732; 1.930366986504617; ...
];
ProblemData = { ...
    [0; 288674.4301724678]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 4304.620413643246]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 5077408.945776063]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {144337.2150862339, 'k2_50', 3, 2152.310206821623, 5, 'k6_15', 2538704.472888032, 'k8_20'};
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
PB.name = 'WFG5_mix';
PB.problem = 'WFG5';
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
PB.pf_expression = 'f1 = d + 2*sin(a*pi/2)*sin(b*pi/2), f2 = d + 4*sin(a*pi/2)*cos(b*pi/2), f3 = d + 6*cos(a*pi/2), a in [0.025,0.9939375912537298], b in [0.025,0.9994083417660038], d = 0.0375';
PB.ps_expression = 'x5 = 0 or 10, x6 = 0 or 12, x7 = 4.8999999999999995, x8 = 0 or 16; x1 to x4 any of their values';
PB.ideal_point = [0.04058266626687202;0.03764594827822434;0.09463599277945686];
PB.nadir_point = [2.037408453088728;4.034234918363061;6.032874217444337];
PB.reference_point_default = [2.2;4.4;6.6];
PB.continuous_front = 'none';
PB.pareto_note = 'WFG5_mix: The distance variables cannot reach the optimum of the continuous problem with the values of x5, x6 and x8, and the smallest distance is d (rounded), whatever the position variables. The values of x2 and x3 do not give all the positions, so the front is a part of the continuous one moved by (d,d,d). The hypervolume is not given. The eight combinations of x5, x6 and x8 have the same distance; in double precision they differ by about 1e-13.';
PB.core = @(xh) WFG5_orig(xh);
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
    error('WFG5_mix: input must be a cell array with exactly 8 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 8, error('WFG5_mix: the point must have 8 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('WFG5_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('WFG5_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('WFG5_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('WFG5_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('WFG5_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('WFG5_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('WFG5_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = WFG5_orig(z)
% WFG5 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG5.
%
%   This file is part of a collection of problems developed for
%   derivative-free multiobjective optimization in
%   A. L. Custódio, J. F. A. Madeira, A. I. F. Vaz, and L. N. Vicente,
%   Direct Multisearch for Multiobjective Optimization, 2011.
%
%   Written by the authors in June 1, 2010.
%   Adapted to MATLAB format in November 2025.
%
% Problem characteristics:
% - Number of variables: 8
% - Number of objectives: 3
%   Bounds: x1 in [0,2], x2 in [0,4], x3 in [0,6], x4 in [0,8], x5 in [0,10], x6 in [0,12], x7 in [0,14], x8 in [0,16]
%
%
%   Input: z is a n-dimensional vector where n = k+l (k=4, l=4)
%   Output: f is a M-dimensional vector (M=3) with the function values
% Parameters
M = 3;      % number of objectives
k = 4;      % number of position-related variables
l = 4;      % number of distance-related variables
n = k + l;  % total number of variables
pi = 4*atan(1);
pi2 = 2*atan(1);
% Parameters S
S = zeros(M, 1);
for m = 1:M
    S(m) = 2*m;
end
% Parameters A
A = ones(M-1, 1);  % neq WFG3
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
% First level mapping - Different from WFG4, deceptive function
AA = 0.35;
BB = 0.001;
CC = 0.05;
t1 = zeros(n, 1);
for i = 1:n
    t1(i) = 1 + (abs(y(i)-AA)-BB) * ((floor(y(i)-AA+BB)*(1-CC+(AA-BB)/BB))/(AA-BB) + (floor(AA+BB-y(i))*(1-CC+(1-AA-BB)/BB))/(1-AA-BB) + 1/BB);
end
% Second level mapping - Identical to WFG4
w = ones(n, 1);
t2 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t1(j);
            denominator = denominator + w(j);
        end
        t2(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : n
            numerator = numerator + w(j)*t1(j);
            denominator = denominator + w(j);
        end
        t2(i) = numerator / denominator;
    end
end
% Define objective function variables - Identical to WFG4
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t2(M), A(i))*(t2(i)-0.5)+0.5;
    else
        x(i) = t2(M);
    end
end
% Define objective function function h - Identical to WFG4
h = zeros(M, 1);
% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * sin(x(i)*pi2);
end
% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * sin(x(i)*pi2);
    end
    h(m) = h(m) * cos(x(M-m+1)*pi2);
end
% Compute h[M]
h(M) = cos(x(1)*pi2);
% The objective functions - Identical to WFG4
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end
% This problem has no inequality constraints
end

