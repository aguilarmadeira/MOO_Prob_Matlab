function varargout = WFG1_mix(varargin)
%WFG1_MIX  Self-contained mixed-variable MOO adaptation of WFG1.
%
% Source: WFG1, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1383244.68561] -> orig [0,2]
%   x2   K labels {k2_1,...,k2_94}, 94 levels, permuted embedding in [0,4]
%   x3   D sorted nonuniform grid [0,...,6], 90 values
%   x4   C [0,2697.16991323] -> orig [0,8]
%   x5   D sorted nonuniform grid [0,...,10], 93 values
%   x6   K labels {k6_1,...,k6_56}, 56 levels, permuted embedding in [0,12]
%   x7   C [0,10845.8531407] -> orig [0,14]
%   x8   K labels {k8_1,...,k8_112}, 112 levels, permuted embedding in [0,16]
%
% Pareto front of this mixed problem: KNOWN (disconnected). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = WFG1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = WFG1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = WFG1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [2; 4; 6; 8; 10; 12; 14; 16];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [1383244.685609635; 4; 6; 2697.169913227445; 10; 12; 10845.85314074135; 16];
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
    'k2_91', 'k2_92', 'k2_93', 'k2_94'};
K2_embed  = [ ...
    0.2863973399898908; 0.0293586380881026; 0.03557664255224584; 1.954063769761986; 0.224326298345393; 1.453759342870277; 2; 0.1709058527580827; ...
    0.005562421765040034; 0.6637237195925154; 1.235380006541256; 0.0110947337252064; 1.085040473765473; 0.2647231525454347; 2.386975420429747; 2.786871110555768; ...
    0.4668544971632497; 1.5116142229639; 0.4968850975152441; 4; 0.700504529591891; 0.1000398206338803; 2.237050453420053; 0.06772957120559367; ...
    0.628094814891609; 0.3090728542111659; 2.022722059471325; 1.820876291553323; 0.1549558208270791; 0.1124675467922566; 2.622575267666102; 2.164207542326318; ...
    3.79664732042712; 0.528013338874826; 0.02382557327713862; 2.464072808747238; 3.315104307859658; 3.897550046247926; 1.037440031073455; 3.599456511038896; ...
    0.001053881852398649; 0.9459525176872712; 3.697285073314981; 1.756330972570814; 0.1257521296715347; 1.693140393021743; 1.28803629014478; 0.4100406531588442; ...
    0.7775633350743045; 0.00210205896353962; 0.5936072707904131; 0.01895400168068765; 1.341979070836214; 1.631296304547163; 3.223341624826648; 3.408373037452003; ...
    1.886784523674704; 1.133891160279718; 0.5602503943844935; 0.4379101913972585; 0.05855835567331465; 0.8178617256065523; 0.05015565848149683; 0.07768817636695055; ...
    0.0003982656993523349; 0.0884523869375274; 3.13307795880103; 0.9910805188493592; 0.9020464988467103; 2.703995309354205; 0.00805260155912272; 0; ...
    2.542603586256007; 0.8593528208012573; 0.1877746451457118; 0.2440372429048795; 0.04250188583825829; 2.957019309615892; 0.3574788199961475; 0.3327624939251128; ...
    1.397217175793763; 0.3832341668733397; 1.570790382288138; 7.545723979764794e-05; 0.1399096664576128; 0.2055767276775772; 2.311303847027019; 1.184001301044586; ...
    3.044306230431613; 3.503154794279737; 0.01471915699267107; 0.003591111793635525; 2.092767352931448; 2.871210014518062; ...
];
D3_vals = [ ...
    0; 0.001858870941458753; 0.006472964580726855; 0.01342973666391579; 0.0225401718477905; 0.0336817963942679; 0.04676505927076199; 0.06171997059023839; ...
    0.07848943719554181; 0.0970254700525835; 0.1172868272954211; 0.1392374534331536; 0.162845394762954; 0.188082016584125; 0.214921420655809; 0.2433400005638225; ...
    0.2733160950534987; 0.3048297127977316; 0.3378623104333912; 0.3723966110968513; 0.4084164542769764; 0.4459066702506312; 0.4848529740725989; 0.5252418753065905; ...
    0.5670606005642771; 0.6102970265674529; 0.6549396219327241; 0.7009773962447824; 0.7483998552652711; 0.7971969613419521; 0.8473590982532594; 0.8988770398579546; ...
    0.9517419220268815; 1.005945217420024; 1.061478712741844; 1.118334488164756; 1.176504898657274; 1.235982556991888; 1.296760318239726; 1.358831265585787; ...
    1.42218869732091; 1.486826114885592; 1.552737211856745; 1.619915863782125; 1.758052188822045; 1.82899844165946; 1.901189393292948; 1.974619700977079; ...
    2.049284156688411; 2.125177681024983; 2.202295317499563; 2.280632227193934; 2.360183683744824; 2.440945068634983; 2.522911866765496; 2.606079662287678; ...
    2.690444134674934; 2.77600105501678; 2.862746282518817; 2.950675761193883; 3; 3.039785516730912; 3.13007165352918; 3.221530351886663; ...
    3.31415786533215; 3.407950518091623; 3.502904702680176; 3.599016877611431; 3.696283565217028; 3.794701349569363; 3.894266874501245; 3.994976841716623; ...
    4.096828008986959; 4.199817188428231; 4.303941244853888; 4.409197094199438; 4.515581702014621; 4.623092082019411; 4.73172529472037; 4.841478446084043; ...
    4.952348686264397; 5.064333208381409; 5.177429247348161; 5.291634078743932; 5.406945017730969; 5.523359418012712; 5.640874670831428; 5.75948820400334; ...
    5.879197480989398; 6; ...
];
D5_vals = [ ...
    0; 0.002918649278164648; 0.01016332709268024; 0.02108628971805833; 0.03539076050198217; 0.05288444105553305; 0.07342672556752382; 0.09690772156036728; ...
    0.1232377859619152; 0.1523415702600256; 0.1841543198019799; 0.2186194231629905; 0.2556867092151911; 0.2953112180602607; 0.3374522863684868; 0.3820728492516193; ...
    0.4291388959540499; 0.4786190377057857; 0.5304841592131254; 0.5847071337377748; 0.6412625873481128; 0.7001267017679533; 0.7612770479280604; 0.8246924442330589; ...
    0.8903528349384677; 0.9582391850503041; 1.028333388920098; 1.10061819028385; 1.175077111934605; 1.251694393560118; 1.330454936544609; 1.411344254744975; ...
    1.4943484304203; 1.579454074628817; 1.666648291516082; 1.755918646007369; 1.847253134490629; 1.940640158136829; 2.036068498554728; 2.133527295519087; ...
    2.233006026546519; 2.334494488122845; 2.437982778410997; 2.543461281289858; 2.650920651592734; 2.760351801429834; 2.985094299249325; 3.100388647951937; ...
    3.217620756381918; 3.336782649271845; 3.457866544345091; 3.580864843922415; 3.705770127049276; 3.832575142102265; 3.961272799837101; 4.091856166844211; ...
    4.224318459381085; 4.358653037553445; 4.494853399819783; 4.632913177796075; 4.772826131339517; 4.914586143891949; 5; 5.058187218065216; ...
    5.203623471452285; 5.350889132649161; 5.499978537473902; 5.650886125370137; 5.803606435983395; 5.958134105899568; 6.114463865535532; 6.272590536172752; ...
    6.432509027125391; 6.594214333034981; 6.757701531284384; 6.922965779524186; 7.09000231330525; 7.258806443811453; 7.429373555687193; 7.601699104954482; ...
    7.775778617014847; 7.951607684731588; 8.129181966588156; 8.308497184918814; 8.489549124207773; 8.672333629453542; 8.856846604595068; 9.043084010996767; ...
    9.231041865989532; 9.420716241465042; 9.612103262520854; 9.805199106153871; 10; ...
];
K6_labels = { ...
    'k6_1', 'k6_2', 'k6_3', 'k6_4', 'k6_5', 'k6_6', 'k6_7', 'k6_8', 'k6_9', 'k6_10', ...
    'k6_11', 'k6_12', 'k6_13', 'k6_14', 'k6_15', 'k6_16', 'k6_17', 'k6_18', 'k6_19', 'k6_20', ...
    'k6_21', 'k6_22', 'k6_23', 'k6_24', 'k6_25', 'k6_26', 'k6_27', 'k6_28', 'k6_29', 'k6_30', ...
    'k6_31', 'k6_32', 'k6_33', 'k6_34', 'k6_35', 'k6_36', 'k6_37', 'k6_38', 'k6_39', 'k6_40', ...
    'k6_41', 'k6_42', 'k6_43', 'k6_44', 'k6_45', 'k6_46', 'k6_47', 'k6_48', 'k6_49', 'k6_50', ...
    'k6_51', 'k6_52', 'k6_53', 'k6_54', 'k6_55', 'k6_56'};
K6_embed  = [ ...
    2.801572092476289; 7.024205597603734; 2.582652566174112; 1.480667683375523; 0.0007985659552618807; 0.9360939395527932; 4.33947102708897; 4.940733433865896; ...
    9.0945535258174; 0.05886725597544494; 6; 5.587979065763998; 8.655452173079418; 0.3107032397803701; 5.929144672893857; 1.190247008517243; ...
    0.8221760157063306; 0.01115325938837377; 1.058724055411474; 3.270926152752662; 6.282161374049098; 1.330838098857881; 1.808701138997386; 7.815010885759111; ...
    8.228973245183306; 0.03800483065146718; 6.647143961189348; 5.258548067975078; 0.1557732259491998; 0.0222461453498348; 1.639901531171863; 7.413457878116818; ...
    2.374051120991763; 9.546381844523978; 0.004214856380967858; 12; 0.6197246196949164; 11.48301189857911; 3.783207762988062; 0.0852208942925658; ...
    3.0309505887945; 3.521634233497586; 4.055777277023311; 0.4497985767287247; 0.2521466692227617; 0; 10.0110403977812; 0.3765085447192604; ...
    0.2005906987687804; 1.987224012922617; 0.5307986541049391; 10.48863122211699; 10.9792551604427; 4.634415083958125; 0.1174158590932426; 0.7167838351139688; ...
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
    'k8_91', 'k8_92', 'k8_93', 'k8_94', 'k8_95', 'k8_96', 'k8_97', 'k8_98', 'k8_99', 'k8_100', ...
    'k8_101', 'k8_102', 'k8_103', 'k8_104', 'k8_105', 'k8_106', 'k8_107', 'k8_108', 'k8_109', 'k8_110', ...
    'k8_111', 'k8_112'};
K8_embed  = [ ...
    0.1531908380164201; 0.4053701948266958; 0.009394482115357121; 13.68437125078073; 1.221308741166783; 11.57702565784071; 1.002554844732518; 8.916430727541448; ...
    12.45503159522963; 3.655172137087892; 7.735672575881837; 0.2313947364763066; 0.06232858649427124; 2.359787215662497; 13.06126514591587; 2.474646995156192; ...
    0.8085460904823815; 11.29264804639487; 2.592703525885872; 9.932170703592176; 3.097391472728917; 0.4470960720273865; 0.6384105106429994; 6.0464568918556; ...
    7.511192266035548; 9.41631220667943; 0.01455150237382041; 4.594627195874737; 0.002756994151951872; 5.474757289250007; 4.763480152746164; 8; ...
    0.07680328998354631; 14.65095383886782; 10.46414888225627; 5.852207250426586; 12.75604758457866; 0.9351778986732442; 6.44610618186262; 3.51066719852552; ...
    3.369550876456002; 1.552898714785174; 4.267531850463994; 6.860754513945296; 12.1582004881267; 0.8705190697158194; 1.83254592258611; 0.5377963712863054; ...
    16; 1.736325954625249; 0; 2.7139817353913; 4.109246105769831; 10.73622692181009; 0.1312090694094956; 1.145589359959563; ...
    0.00549906448843997; 8.672436259413148; 0.7492261012840962; 1.931806529303687; 7.964018409604192; 4.935898541117271; 6.244416544415783; 0.4912254607793922; ...
    0.2942192885140743; 7.290558554128606; 10.19613598999578; 7.07375237350125; 0.001041877893179687; 0.2032351609736884; 0.3289722517859339; 9.672235366827937; ...
    8.196248555152392; 0.02902423637738736; 0.0001973989478716752; 2.139556715461498; 9.164383331233251; 5.661647483751133; 5.11190355305309; 0.09306982109937856; ...
    15.65623307101312; 1.381302547450853; 15.31681365080039; 2.248098964812812; 5.29151619443299; 11.86553747308344; 0.03850586254815339; 8.432381665139967; ...
    11.01238753728109; 14.98172588678095; 3.231800078652606; 14.00229268565002; 4.429318287785354; 0.04958437387531277; 13.3707008701256; 1.072681610607938; ...
    0.02106590540103727; 2.838506265188946; 0.3660088949698192; 14.32448147816787; 3.954439070407594; 0.2617078943167842; 1.299869909443485; 2.034134625900311; ...
    1.643119413799747; 6.651545618785393; 0.6925256202039168; 0.1771830792066773; 0.5868459460229075; 0.1111865152970485; 3.803088550691405; 1.465635884545533; ...
];
ProblemData = { ...
    [0; 1383244.685609635]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 2697.169913227445]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 10845.85314074135]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {691622.3428048174, 'k2_7', 3, 1348.584956613722, 5, 'k6_11', 5422.926570370676, 'k8_32'};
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
PB.name = 'WFG1_mix';
PB.problem = 'WFG1';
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
PB.pf_type = 'disconnected';
PB.pf_expression = 'f1 = d + 2*(1-cos(a*pi/2))*(1-cos(b*pi/2)), f2 = d + 4*(1-cos(a*pi/2))*(1-sin(b*pi/2)), f3 = d + 6*(1-a-cos(10*pi*a+pi/2)/(10*pi)), a in [0,1/3] U [0.5363169951946078,1], b in [0,1], d = 0.6675231385806664';
PB.ps_expression = 'x5 = 3.457866544345091, x6 = 4.33947102708897, x7 = 4.8999999999999995, x8 = 5.661647483751133; x1 to x4 any of their values';
PB.ideal_point = [0.6675231385806664;0.6675231385806664;0.6675231385806664];
PB.nadir_point = [2.667523138580666;4.667523138580666;6.667523138580666];
PB.reference_point_default = [2.867523138580666;5.06752313858067;7.26752313858067];
PB.continuous_front = 'none';
PB.pareto_note = 'WFG1_mix: The distance variables cannot reach the optimum of the continuous problem with the values of x5, x6 and x8, and the smallest distance is d (rounded), whatever the position variables. The values of x2 leave out the interval (1/3, 0.5363) of a, so the front is a part of the continuous one moved by (d,d,d). The hypervolume is not given.';
PB.core = @(xh) WFG1_orig(xh);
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
    error('WFG1_mix: input must be a cell array with exactly 8 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 8, error('WFG1_mix: the point must have 8 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('WFG1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('WFG1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('WFG1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('WFG1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('WFG1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('WFG1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('WFG1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = WFG1_orig(z)
% WFG1 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG1.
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
% First level mapping
t1 = zeros(n, 1);
for i = 1:n
    if i <= k
        t1(i) = y(i);
    else
        t1(i) = abs(y(i)-0.35)/abs(floor(0.35-y(i))+0.35);
        % 0.35*zmax is not always a floating-point number, and the scaling also rounds:
        % within rounding error the variable is at its optimum. Without this, the
        % power 0.02 below turns an error of 1e-16 into 0.48.
        if abs(y(i)-0.35) <= 4*eps
            t1(i) = 0;
        end
    end
end
% Second level mapping
AA = 0.8;
BB = 0.75;
CC = 0.85;
t2 = zeros(n, 1);
for i = 1:n
    if i <= k
        t2(i) = t1(i);
    else
        % b_flat of the WFG toolkit, one branch per interval. The single formula gives
        % -1.1e-16 at t1 = 0, and the power 0.02 below then returns complex values.
        if t1(i) < BB
            t2(i) = AA*t1(i)/BB;
        elseif t1(i) <= CC
            t2(i) = AA;
        else
            t2(i) = AA + (1-AA)*(t1(i)-CC)/(1-CC);
        end
        t2(i) = min(max(t2(i), 0), 1);
    end
end
% Third level mapping
AAA = 0.02;
t3 = zeros(n, 1);
for i = 1:n
    t3(i) = t2(i)^AAA;
end
% Fourth level mapping
w = zeros(n, 1);
for i = 1:n
    w(i) = 2*i;
end
t4 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t3(j);
            denominator = denominator + w(j);
        end
        t4(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : n
            numerator = numerator + w(j)*t3(j);
            denominator = denominator + w(j);
        end
        t4(i) = numerator / denominator;
    end
end
% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t4(M), A(i))*(t4(i)-0.5)+0.5;
    else
        x(i) = t4(M);
    end
end
% Define objective function function h
alpha = 1;
AAAA = 5;
h = zeros(M, 1);
% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * (1-cos(x(i)*pi2));
end
% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * (1-cos(x(i)*pi2));
    end
    h(m) = h(m) * (1-sin(x(M-m+1)*pi2));
end
% Compute h[M]
h(M) = (1-x(1)-(cos(2*AAAA*pi*x(1)+pi2))/(2*AAAA*pi))^alpha;
% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end
% This problem has no inequality constraints
end

