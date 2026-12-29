function varargout = WFG3_mix(varargin)
%WFG3_MIX  Self-contained mixed-variable MOO adaptation of WFG3.
%
% Source: WFG3, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,1128208.05017] -> orig [0,2]
%   x2   K labels {k2_1,...,k2_122}, 122 levels, permuted embedding in [0,4]
%   x3   D sorted nonuniform grid [0,...,6], 74 values
%   x4   C [0,2032261.75474] -> orig [0,8]
%   x5   D sorted nonuniform grid [0,...,10], 58 values
%   x6   K labels {k6_1,...,k6_124}, 124 levels, permuted embedding in [0,12]
%   x7   C [0,13833618.4265] -> orig [0,14]
%   x8   K labels {k8_1,...,k8_69}, 69 levels, permuted embedding in [0,16]
%
% Pareto front of this mixed problem: KNOWN (mixed). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
%
% Usage:
%   PB = WFG3_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = WFG3_mix(xcell)              % also valid; PB is memoized persistently
%   PD = WFG3_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [2; 4; 6; 8; 10; 12; 14; 16];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [1128208.050172737; 4; 6; 2032261.754740155; 10; 12; 13833618.42647037; 16];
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
    'k2_101', 'k2_102', 'k2_103', 'k2_104', 'k2_105', 'k2_106', 'k2_107', 'k2_108', 'k2_109', 'k2_110', ...
    'k2_111', 'k2_112', 'k2_113', 'k2_114', 'k2_115', 'k2_116', 'k2_117', 'k2_118', 'k2_119', 'k2_120', ...
    'k2_121', 'k2_122'};
K2_embed  = [ ...
    1.189460342354002; 1.713880447679956; 3.394402721262214; 1.11274368813608; 1.812263354990395; 0.002957590914789943; 0.1093070406657796; 2.781346629797917; ...
    0.5769260194466824; 0.629544403316877; 0.3926394191763743; 2.717593166806126; 0.007826311422211523; 0.2180223941483882; 0.1900747830550072; 0.3156264564613329; ...
    0.2328408844706034; 3.689955857347134; 0.1407557398512543; 0.4134375911483906; 0.1522801050610391; 0.5516164253898789; 0.04130751933512147; 1.075499960078006; ...
    0.005899172168841792; 0.001909427235741985; 0.02666822584049675; 2.072363278738001; 0.8673752788726856; 0.2807495583594692; 0.09087221695029002; 1.572274418301943; ...
    2.238266296750599; 0.03113601737519214; 1.310170220880278; 2.018712369516987; 2.845964118991201; 3.182127281507992; 0.3724647141127508; 0.06686356625626015; ...
    1.481805052805264; 0.00056035869331347; 1.038993714696613; 1.003220719518095; 0.933857364158763; 0.2037691383464382; 0.0598000311109269; 1.913864198888831; ...
    0.1643368849461133; 0.4569258144671839; 3.251997863930193; 0.7135426394109238; 0.7729772401991135; 2.126836863309056; 0.0002117615426935268; 0.03601243719404305; ...
    0.9681767051002742; 3.322755281437683; 2.295229207811972; 2.977804411783625; 0.01007801737042707; 2.592664968577604; 3.614716792951228; 1.35192575900777; ...
    0.8037392131254742; 2.353028919372689; 0.5269666454990709; 1.269176828995655; 0; 0.3529080184704912; 3.766100629505938; 0.4796264365415134; ...
    0.09984150932266923; 0.1297568510576011; 0.5029716713893251; 0.434864616777393; 2.182136688524763; 1.618685678520847; 0.8352037223954345; 0.04703094929660242; ...
    3.113140329663729; 0.08239143797983627; 0.07439125903883138; 0.9002583506590566; 0.001117684123126323; 0.01891642871322152; 4.01213098012972e-05; 3.540380331882614; ...
    3.466943353606078; 3.045033786362456; 4; 3.921119635669508; 0.6848607657899392; 1.965880547022156; 0.1192763601826618; 0.01561025843558148; ...
    2.654700397171516; 0.1769328847016464; 0.6029003796657952; 0.2482308385921031; 2; 0.02259864439024021; 1.526648825294786; 0.01266827688382239; ...
    0.05319209458074066; 1.228941556041275; 2.411668907303187; 1.665886424599781; 2.531483508929362; 0.2978902978650944; 1.862659688587999; 1.39444743901872; ...
    3.843154197983259; 1.437739225537325; 2.471152626038939; 0.3339638014911879; 0.004281642460370545; 2.911448948056844; 0.6568629345267313; 1.762671511917644; ...
    0.264198385556084; 1.150729095217777; ...
];
D3_vals = [ ...
    0; 0.002655645507495667; 0.009247494769860698; 0.01918617319951751; 0.03220164712392077; 0.04811894644424732; 0.06681013554534787; 0.08817522452209912; ...
    0.112132648171169; 0.1386138477454467; 0.1675599037290221; 0.1989193060356936; 0.232646404531572; 0.2687002907207694; 0.3070439655059025; 0.3476437039702079; ...
    0.390468560117189; 0.4354899736649916; 0.4826814529417673; 0.5320183156394285; 0.5834774743085782; 0.6370372569728596; 0.6926772556793888; 0.7503781975374416; ...
    0.810121834055112; 0.8718908455096654; 0.9356687577791927; 1.001439869586973; 1.069189188511356; 1.13890237442497; 1.210565689270462; 1.284165952272351; ...
    1.359690499837782; 1.437127149522186; 1.516464167535491; 1.597690239345807; 1.765766224869113; 1.852595377455039; 1.941272019167567; 2.03178657571973; ...
    2.124129763050995; 2.218292571593363; 2.314266251748506; 2.412042300456421; 2.511612448750405; 2.612968650205401; 2.71610307019739; 2.821008075900667; ...
    2.927676226957892; 3; 3.036100266764693; 3.146273114316814; 3.258187856573044; 3.371837741291947; 3.487216170304544; 3.604316693188766; ...
    3.723133001314749; 3.84365892223298; 3.965888414379802; 4.089815562077155; 4.215434570805447; 4.342739762730305; 4.471725572465596; 4.602386543056621; ...
    4.734717322168678; 4.868712658467458; 5.004367398178768; 5.141676481816133; 5.280634941065638; 5.421237895818297; 5.563480551340849; 5.707358195576695; ...
    5.852866196569167; 6; ...
];
D5_vals = [ ...
    0; 0.006909160155014132; 0.02405909305940276; 0.04991643011958841; 0.08377862806102776; 0.1251904693361619; 0.1738191054333573; 0.2294043938499974; ...
    0.2917341274028168; 0.3606299376452444; 0.4359385343996078; 0.5175259045100991; 0.6052732805865503; 0.6990742314998842; 0.7988324971548846; 0.9044603358516622; ...
    1.015877235772902; 1.133008891985642; 1.255786381434055; 1.384145488461686; 1.518026146736261; 1.657371972544254; 1.802129870766412; 1.952249699360702; ...
    2.107683981450857; 2.268387656527908; 2.434317864072117; 2.605433754265543; 2.96306825727222; 3.149513819418664; 3.340998715688105; 3.537489999367236; ...
    3.738955975540318; 3.945366116550473; 4.15669098551967; 4.372902166948071; 4.59397220355673; 4.819874538656438; 5; 5.050583463424952; ...
    5.286074068557989; 5.526322199829786; 5.771304417158435; 6.020997956821907; 6.275380696513886; 6.534431122965715; 6.798128301892593; 7.06645185004986; ...
    7.339381909209046; 7.616899121884241; 7.89898460865738; 8.185619946967046; 8.476787151239197; 8.772468654250602; 9.072647289626417; 9.377306275383123; ...
    9.686429198436233; 10; ...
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
    'k6_111', 'k6_112', 'k6_113', 'k6_114', 'k6_115', 'k6_116', 'k6_117', 'k6_118', 'k6_119', 'k6_120', ...
    'k6_121', 'k6_122', 'k6_123', 'k6_124'};
K6_embed  = [ ...
    0.1724786268390482; 8.588751651098232; 6.455734055514958; 6.955871657499446; 1.317891238224007; 0.2145634704444335; 7.477910718883535; 1.738919322844569; ...
    6.620029700485371; 0.07691800301358079; 2.596575975588211; 0.4392148787868233; 3.209438185701209; 11.30951469201372; 6.786738892712928; 1.519906958527508; ...
    0.4059756538290926; 3.660631484874071; 10.86240011999203; 3.318997841969953; 0.9103476502134804; 1.591003245744564; 2.058039976742056; 0.5877224563474804; ...
    9.379595890405941; 8.782658409927429; 7.656836805383425; 0.005507277865105985; 1.894561171021474; 0.315269539624516; 0.7159614030978005; 0.06518028637179707; ...
    2.501732762924284; 1.192460048601686; 10.42577030944645; 5.822484219638967; 0.1534196431262813; 5.083996718662441; 1.975314097082529; 0.03653855960852986; ...
    4.804843704040813; 8.022117021663263; 0.02257308938207471; 6.29384186964222; 12; 7.838235683329826; 5.520075204784355; 0.008530450741544886; ...
    0.3440236139761156; 3.544582638397843; 0.00322368766730305; 0.1928516738068083; 5.372388264483757; 0.5103198180516564; 5.977227201861529; 9.178071210757011; ...
    1.383365654391277; 0.01701472551546957; 2.408941742896582; 0.6715728282980933; 8.208490433161504; 7.127437958322791; 9.583678429890425; 11.08464237366852; ...
    2.996724347398019; 1.074283762779303; 2.693484147773378; 3.899300621925443; 0.2376380383430957; 0.0001157201475142264; 2.142752347234743; 6.134342990787927; ...
    11.53702589345524; 0.08980425966916604; 0.8591920199696723; 5.227032313071063; 0.5482244234496266; 0.05455983196903422; 10.64277906798018; 4.534842668891701; ...
    8.397365475301211; 0.04502398894370792; 11.76718475243711; 1.664002606241109; 7.301447697843245; 4.403246756909745; 2.893545854482765; 3.10201772195751; ...
    0.2620987799877945; 1.81576752053666; 1.017877236775509; 1.254261085977068; 0.8097537310923298; 0.1191414800409248; 1.450699299123276; 0.0006107746003233118; ...
    4.668704646615046; 3.430708692244065; 4.1468086682651; 0.4739897242182711; 9.790328022004275; 2.79246992904551; 0.287968519574322; 0.1038691050985263; ...
    9.999553810423972; 1.132472786457264; 4.943270775792579; 5.670103693608644; 0.01234935498295309; 2.318190028353484; 10.21136489040234; 0.1356493199571707; ...
    0.6288325016607648; 6; 0.3742520376261897; 8.979095148322559; 4.021944052755331; 3.778866940782435; 0.7620159037924032; 0; ...
    4.273905815816784; 0.02906758683932721; 0.001616218188595062; 0.9632372563201457; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44', 'k8_45', 'k8_46', 'k8_47', 'k8_48', 'k8_49', 'k8_50', ...
    'k8_51', 'k8_52', 'k8_53', 'k8_54', 'k8_55', 'k8_56', 'k8_57', 'k8_58', 'k8_59', 'k8_60', ...
    'k8_61', 'k8_62', 'k8_63', 'k8_64', 'k8_65', 'k8_66', 'k8_67', 'k8_68', 'k8_69'};
K8_embed  = [ ...
    0.003377307323481089; 1.066382541036491; 6.935496579237856; 4.750943309993652; 13.32035841997572; 7.649386456402629; 0.4253217713175946; 0.8483412440890082; ...
    6.59376479141282; 1.186438957513809; 0.09408373737217879; 10.92259364210767; 8; 0.2489622972393153; 0.5743491774985175; 3.958942773212942; ...
    14.89374923767283; 0.1607306097149689; 3.713494028830671; 12.3279310350834; 11.38003034472701; 16; 8.797528434697437; 1.449287721951217; ...
    2.069444516575468; 5.628400795230999; 0.2020417104608079; 0.06828634819148896; 12.81854248004857; 0; 6.262062360354469; 0.03045275598628694; ...
    0.01782553492177811; 3.477159351383684; 0.008936955665471388; 14.35789087117743; 10.04037322704872; 9.201181885060162; 0.9537288047982475; 2.82183780712404; ...
    1.743297976832633; 0.4965769429506772; 8.404398118925668; 2.428659649440863; 0.6587985041611001; 0.360417506545848; 0.7500793934031843; 0.04716953479526452; ...
    5.03381081065306; 13.83345079697854; 2.620948818123355; 0.3016911966859404; 15.44109584284257; 7.28734254510488; 1.314030882765877; 4.213603334396742; ...
    4.477571930441461; 11.84845144328439; 5.94030337478145; 0.0006398800825496474; 2.244861767510024; 5.326266413661953; 3.249839392381296; 8.021711060847016; ...
    0.1248189758436561; 1.902295004273151; 9.615437447590249; 10.47606648064064; 1.592335682550558; ...
];
ProblemData = { ...
    [0; 1128208.050172737]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 2032261.754740155]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 13833618.42647037]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {564104.0250863686, 'k2_101', 3, 1016130.877370078, 5, 'k6_114', 6916809.213235187, 'k8_13'};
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
PB.name = 'WFG3_mix';
PB.problem = 'WFG3';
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
PB.pf_type = 'mixed';
PB.pf_expression = 'f1 = d + 2*a*(1/2+e), f2 = d + 4*a*(1/2-e), f3 = d + 6*(1-a), with a in [0,1], d = 0.004686552159319833, abs(e) <= d/2; and with a in (0.6658855746401133,1], d in (0.004686552159319833,0.9990387179649427], e = d/2';
PB.ps_expression = 'x5 = 3.537489999367236, x6 = 4.273905815816784, x7 = 4.924850695827124 or 4.886618856093087, x8 = 5.628400795230999; and x1 to x4 any of their values (first part); and x3 = 6, x4 = 8, (x1/2 + x2/4)/2 in (0.6658855746401133,1], x5 to x8 any of their values (second part)';
PB.ideal_point = [0.004686552159319833;0.004686552159319833;0.004686552159319833];
PB.nadir_point = [2.998077435929885;2.01405965647796;6.00468655215932];
PB.reference_point_default = [3.3;2.2;6.6];
PB.continuous_front = 'part';
PB.pareto_note = 'WFG3_mix: The first part has the smallest distance d (rounded) that the values of x5, x6 and x8 allow, and minimises a weighted sum with positive weights; the second part has larger d, and for a > 2/3 it belongs to the surface of the continuous front. The hypervolume is not given.';
PB.core = @(xh) WFG3_orig(xh);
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
    error('WFG3_mix: input must be a cell array with exactly 8 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 8, error('WFG3_mix: the point must have 8 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('WFG3_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('WFG3_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('WFG3_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('WFG3_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('WFG3_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('WFG3_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('WFG3_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = WFG3_orig(z)
% WFG3 function
%
%   As described by Huband et al. in "A review of multiobjective test problems
%   and a scalable test problem toolkit", IEEE Transactions on Evolutionary 
%   Computation 10(5): 477-506, 2006.
%
%   Example WFG3.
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
% Parameters A - Different from WFG1 and WFG2
A = zeros(M-1, 1);
for i = 1:M-1
    if i <= 1
        A(i) = 1;
    else
        A(i) = 0;
    end
end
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
% Second level mapping - Same as WFG2
AA = 2;
t2 = zeros(k+l/2, 1);
for i = 1:k+l/2
    if i <= k
        t2(i) = t1(i);
    else
        sum_val = 0;
        start_idx = k + 2*(i-k) - 1;
        end_idx = k + 2*(i-k);
        num_items = end_idx - start_idx + 1;
        
        for ii = start_idx:end_idx
            inner_sum = 0;
            for jj = 0:AA-2
                % This part uses the modulo to build cyclic pairs
                idx1 = ii;
                idx2 = start_idx + mod(ii + jj - start_idx + 1, num_items);
                inner_sum = inner_sum + abs(t1(idx1) - t1(idx2));
            end
            sum_val = sum_val + (t1(ii) + inner_sum);
        end
        
        divisor = (num_items / AA) * ceil(AA/2) * (1 + 2*AA - 2*ceil(AA/2));
        t2(i) = sum_val / divisor;
    end
end
% Third level mapping - Same as WFG2
w = ones(n, 1);
t3 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        numerator = 0;
        denominator = 0;
        for j = floor((i-1)*k/(M-1))+1 : floor(i*k/(M-1))
            numerator = numerator + w(j)*t2(j);
            denominator = denominator + w(j);
        end
        t3(i) = numerator / denominator;
    else
        numerator = 0;
        denominator = 0;
        for j = k+1 : k+l/2
            numerator = numerator + w(j)*t2(j);
            denominator = denominator + w(j);
        end
        t3(i) = numerator / denominator;
    end
end
% Define objective function variables
x = zeros(M, 1);
for i = 1:M
    if i <= M-1
        x(i) = max(t3(M), A(i))*(t3(i)-0.5)+0.5;
    else
        x(i) = t3(M);
    end
end
% Define objective function function h - Different from WFG1 and WFG2
h = zeros(M, 1);
% Compute h[1]
h(1) = 1.0;
for i = 1:M-1
    h(1) = h(1) * x(i);
end
% Compute h[m] for m = 2,...,M-1
for m = 2:M-1
    h(m) = 1.0;
    for i = 1:M-m
        h(m) = h(m) * x(i);
    end
    h(m) = h(m) * (1-x(M-m+1));
end
% Compute h[M]
h(M) = 1 - x(1);
% The objective functions
f = zeros(M, 1);
for m = 1:M
    f(m) = x(M) + S(m)*h(m);
end
% This problem has no inequality constraints
end

