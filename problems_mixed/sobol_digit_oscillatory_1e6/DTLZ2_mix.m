function varargout = DTLZ2_mix(varargin)
%DTLZ2_MIX  Self-contained mixed-variable MOO adaptation of DTLZ2.
%
% Source: DTLZ2, n=12, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K,D,C,D,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,286.682298874] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_47}, 47 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 23 values
%   x4   C [0,832160.105746] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 53 values
%   x6   K labels {k6_1,...,k6_103}, 103 levels, permuted embedding in [0,1]
%   x7   C [0,240393.621296] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_44}, 44 levels, permuted embedding in [0,1]
%   x9   D sorted nonuniform grid [0,...,1], 55 values
%   x10  C [0,627.581656971] -> orig [0,1]
%   x11  D sorted nonuniform grid [0,...,1], 56 values
%   x12  K labels {k12_1,...,k12_56}, 56 levels, permuted embedding in [0,1]
%
% Centre shift (since 1.1.0, positions of 1.2.0): the centre is not Pareto optimal. C and D values are mapped to the original
% coordinates by an increasing piecewise-affine bijection (see centre_shift); K embeddings are unchanged and
% x_anchor was moved with them. The reachable original points, hence the Pareto front, are unchanged.
% The ranges listed above for D are those of the original grid.
%
% Pareto front of this mixed problem: KNOWN (sphere). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: partly in this problem.
%
% Usage:
%   PB = DTLZ2_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = DTLZ2_mix(xcell)              % also valid; PB is memoized persistently
%   PD = DTLZ2_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
centre_knots = [NaN;NaN;0.727043;0.301325;0.522159;0.704093;0.787119;0.718020;0.425659;0.257286;0.526900;0.589292];   % see centre_shift
lb_orig = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; 0; 0; ...
];
ub_orig = [ ...
    1; 1; 1; 1; 1; 1; 1; 1; ...
    1; 1; 1; 1; ...
];
lb_C_work = [ ...
    0; 0; 0; 0; 0; 0; 0; 0; ...
    0; 0; 0; 0; ...
];
ub_C_work = [ ...
    286.6822988735987; 1; 1; 832160.1057456257; 1; 1; 240393.6212957841; 1; ...
    1; 627.5816569706712; 1; 1; ...
];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K', 'D', 'C', 'D', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39', 'k2_40', ...
    'k2_41', 'k2_42', 'k2_43', 'k2_44', 'k2_45', 'k2_46', 'k2_47'};
K2_embed  = [ ...
    0.01993256672656174; 0.02566736012285106; 0.518972697071215; 0.1523026680213802; 0.1702925457574216; 0.0575557197941169; 0.8505610623399249; 0.07929926506234411; ...
    0.2542829487984247; 0.7586866812557137; 0.4185440302729585; 0.03226440409471924; 0.3037809103142612; 1; 0.001427158522414571; 0.484095008732746; ...
    0.000102183601140859; 0.3878370271137618; 0.9486177289434077; 0.5552738301358687; 0.03975723697922781; 0.5; 0.8038583011441165; 0.007532587841011927; ...
    0.002846591729049642; 0.0005393282802265025; 0.7150315140247189; 0.04817760975936096; 0.25; 0.1197815272731851; 0.2314393627132737; 0.1354731389230348; ...
    0.5930145398009845; 0.06792039855916079; 0; 0.8988094450902913; 0.3584860128066423; 0.75; 0.09171885306265237; 0.3304733165350219; ...
    0.2783903890624866; 0.01090476974867168; 0.1052047179108271; 0.209839954818255; 0.004863055369599216; 0.6728778942019717; 0.4506243542046597; ...
];
D3_orig = [ ...
    0; 0.00383388581871505; 0.01335036583638164; 0.02769857540753147; 0.04648867399628546; 0.06946806185667451; 0.09645204169410679; 0.1272962607031401; ...
    0.1618829653374247; 0.2001131791305781; 0.2419018415216719; 0.3358655169114637; 0.3879155674849234; 0.4432713258424357; 0.5; 0.5018841042055489; ...
    0.5637092266501682; 0.6287054614459027; 0.6968345632604117; 0.7680608988923949; 0.8423511375962451; 0.9196739921076859; 1; ...
];
D5_orig = [ ...
    0; 0.0008150682601490237; 0.002838232531990098; 0.005888602512838991; 0.009883299717957457; 0.01476862248662935; 0.02050530493831583; 0.02706265826392272; ...
    0.03441564854676916; 0.04254323379967431; 0.05142733049937194; 0.06105212921790108; 0.07140361905843856; 0.08246924442330589; 0.09423764958379371; 0.1066984837196769; ...
    0.1198422489143653; 0.1336601794725978; 0.1481441445949807; 0.1632865688103707; 0.1790803661401767; 0.1955188850414826; 0.2125958619242862; 0.2303053815708122; ...
    0.2486418431708222; 0.2675999309710517; 0.3073609974841308; 0.3281545557154976; 0.3495508621847438; 0.3715457004200283; 0.3941350249899448; 0.4173149491963002; ...
    0.4410817340144879; 0.4654317781205242; 0.490361608868758; 0.5; 0.5158678741047318; 0.541947334714562; 0.5685968578262381; 0.5958134105899568; ...
    0.6235940544744281; 0.6519359400243885; 0.6808363020315714; 0.7102924550773593; 0.7403017894104496; 0.7708617671272382; 0.8019699186263977; 0.8336238393123783; ...
    0.8658211865253833; 0.8985596766778257; 0.9318370825794122; 0.9656512309348727; 1; ...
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
    'k6_101', 'k6_102', 'k6_103'};
K6_embed  = [ ...
    0.4780866535251643; 0.2173224594614802; 0.002222161180646652; 0.7209341592474923; 0.0007192627980831311; 0.1479034770156048; 0.03103605893441732; 0.7806392318116299; ...
    0.2474339233258089; 0.0821269301728673; 0.01356553727584964; 0.09952098015940987; 0.05736244482552075; 0.01556014357745721; 0.4480582229246387; 0.01172863702750276; ...
    0.7016459147603222; 0.3647028139717122; 0; 0.54158248029389; 0.003796291807981354; 0.1557379475246596; 0.9084523850121582; 0.3027607989141932; ...
    0.6097432615166276; 0.22710675009058; 0.1638093011327097; 0.377903555740975; 0.3146131756658163; 0.1721195412311013; 0.1057556470999881; 0.2798482456525913; ...
    0.3267318902716259; 0.4629304148033677; 0.1985032458127983; 0.5092573762554133; 0.000211081707717568; 0.0004210208143703044; 0.03423068646356889; 7.976852789834618e-05; ...
    0.5; 0.9535853882519332; 0.01004566310718556; 0.8219898150652887; 0.4191598002251651; 0.5750738678162601; 0.1329370421033204; 0.493528468325923; ...
    0.06664890881478067; 0.8863632679151863; 0.5922605880411753; 0.1258009385341615; 0.008512691079685759; 0.02518685962736163; 0.2371432964667625; 0.01771610436594356; ...
    0.005880233585761174; 0.3391186258224272; 0.8011589050030357; 0.0225260941591155; 0.001114095932611132; 0.257980435954141; 0.6456022116492058; 0.5252748824328543; ...
    0.002948095924704032; 0.433468536202366; 0.6275233266905449; 0.04887815257640828; 0.6639813343139227; 0.6826621026317293; 0.004772017549445492; 0.8645906748111585; ...
    0.04493025288644484; 0.1403038604693765; 0.04117490651006876; 0.07675786637299886; 0.5581816518293632; 0.08770891235737435; 0.05302132775556301; 0.4051304475728829; ...
    0.9308593273545517; 0.7604294524790253; 0.2911730608179709; 0.06190411736149512; 0.09350615943576296; 1.511330990270877e-05; 0.02003694828893492; 0.8431332963732509; ...
    0.2077885798252811; 0.001612853361883124; 0.9766318531989492; 0.07159933499747269; 0.1806706463194631; 0.007125635997710421; 0.3913788975221543; 0.11221239812315; ...
    0.03760933227306802; 1; 0.3517750497019375; 0.2687846207320332; 0.7405282152052746; 0.02802246879463026; 0.118893437767072; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34', 'k8_35', 'k8_36', 'k8_37', 'k8_38', 'k8_39', 'k8_40', ...
    'k8_41', 'k8_42', 'k8_43', 'k8_44'};
K8_embed  = [ ...
    0.2002120168644218; 0.1408264880403315; 0.001677902487669028; 0.4559778765874937; 1; 0.03793308384698292; 0.8919837914617662; 0.003346722363728435; ...
    0.05664215291824268; 0.0467423665854797; 0.743286660062327; 0.1078333550919089; 0.1592750302375037; 0.0001201367023077076; 0.01766410653640092; 0.6101533682290863; ...
    0.03017697524530363; 0.6528324123000528; 0.9450918184905769; 0.2467076899111482; 0.07985364198580791; 0.2721019959185241; 0.5691478603558253; 0.4214700492172002; ...
    0.7910988687289068; 0.02343460994055678; 0.0676679457154775; 0; 0.3885356750588577; 0.3571535587092933; 0.1236886128097671; 0.09323171324606479; ...
    0.6972039587252908; 0.005717467663310111; 0.5; 0.2989590754353167; 0.008856022423939207; 0.01282067829283445; 0.2227524621131559; 0.49207993265237; ...
    0.0006340853162767534; 0.8406586495479124; 0.5297965944561061; 0.3273020614141733; ...
];
D9_orig = [ ...
    0; 0.000761537391948875; 0.002651827222128617; 0.005501859438166676; 0.009234198727952257; 0.01379867037036738; 0.01915858733228839; 0.02528527633960777; ...
    0.03215534761682876; 0.03974914114181265; 0.04804976105464343; 0.05704243623598523; 0.06671407597632657; 0.07705294928627936; 0.08804844624217481; 0.09969089582990998; ...
    0.1119714239232519; 0.1248818405275287; 0.1384145488461686; 0.152562470938808; 0.167318986209456; 0.1826778799655618; 0.1986332999880807; 0.2151797195503111; ...
    0.2323119056838861; 0.2500248917558563; 0.2683139536191927; 0.3066024978938952; 0.3265935688539514; 0.3471438620808935; 0.3682495978332776; 0.3899071446778241; ...
    0.4121130091561485; 0.4348638264667876; 0.4581563520354628; 0.4819874538656438; 0.5; 0.5063541055772591; 0.5312533800545116; 0.5566824436346978; ...
    0.5826385507791135; 0.609119039174876; 0.6361213252230462; 0.6636428998740268; 0.6916813247759668; 0.7202342287060057; 0.7492993042577012; 0.7788743047610344; ...
    0.8089570414140125; 0.8395453806071944; 0.8706372414244526; 0.9022305933050443; 0.9343234538535935; 0.9669138867859397; 1; ...
];
D11_orig = [ ...
    0; 0.0007367958294325679; 0.002565672097387028; 0.005323109713354117; 0.008934189158453704; 0.01335036583638164; 0.01853614463778999; 0.0244637838536019; ...
    0.03111065361794399; 0.03845773264247045; 0.04648867399628546; 0.05518918645844859; 0.06454660462306602; 0.07454957862846627; 0.08518784325643104; 0.09645204169410679; ...
    0.108333588126447; 0.1208245586432391; 0.1339176032599776; 0.1476058739912635; 0.1618829653374247; 0.176742864514846; 0.192179909437029; 0.2081887529349083; ...
    0.2247643320538494; 0.2419018415216719; 0.259596710674; 0.2966412997314719; 0.3159828814646624; 0.3358655169114637; 0.3562855491303235; 0.3772394646694748; ...
    0.3987238835693844; 0.4207355503475095; 0.4432713258424357; 0.4663281798129614; 0.4899031842029747; 0.5; 0.5139935069956447; 0.5385964065910392; ...
    0.5637092266501682; 0.5893293913559414; 0.6154544010478789; 0.6420818281928101; 0.669209313658415; 0.6968345632604117; 0.7249553445576082; 0.7535694838719715; ...
    0.7826748635134226; 0.812269419191285; 0.8423511375962451; 0.872918054138379; 0.9039682508282869; 0.9354998542896787; 0.9675110338929122; 1; ...
];
K12_labels = { ...
    'k12_1', 'k12_2', 'k12_3', 'k12_4', 'k12_5', 'k12_6', 'k12_7', 'k12_8', 'k12_9', 'k12_10', ...
    'k12_11', 'k12_12', 'k12_13', 'k12_14', 'k12_15', 'k12_16', 'k12_17', 'k12_18', 'k12_19', 'k12_20', ...
    'k12_21', 'k12_22', 'k12_23', 'k12_24', 'k12_25', 'k12_26', 'k12_27', 'k12_28', 'k12_29', 'k12_30', ...
    'k12_31', 'k12_32', 'k12_33', 'k12_34', 'k12_35', 'k12_36', 'k12_37', 'k12_38', 'k12_39', 'k12_40', ...
    'k12_41', 'k12_42', 'k12_43', 'k12_44', 'k12_45', 'k12_46', 'k12_47', 'k12_48', 'k12_49', 'k12_50', ...
    'k12_51', 'k12_52', 'k12_53', 'k12_54', 'k12_55', 'k12_56'};
K12_embed  = [ ...
    0.6512509071465926; 0.02589193664836417; 0.3616225855907475; 0.9569176582149257; 6.654716293849005e-05; 0.2334643410396907; 1; 0.09918725070977025; ...
    0.0009294382823644804; 0.5; 0.252579215732875; 0.03137571205993837; 0.4656649221469998; 0.1366584609309886; 0.1507250949164488; 0.001853845445819567; ...
    0.02101222243523014; 0.5539286634324457; 0.0780078282960661; 0.215221047181176; 0.01671589156406504; 0.04423322117541159; 0.4940953894078214; 0.03748321472739372; ...
    0.0003512380317473215; 0.009784654924436885; 0.0597319862594974; 0.003167069220955598; 0.834253366481767; 0.7955318203769981; 0.7578794604847833; 0.6857477704319422; ...
    0.4382123389979232; 0.1233889736146269; 0.0516437183079097; 0; 0.01298110216243332; 0.06851466797552755; 0.004905604664620412; 0.3379814397519426; ...
    0.08822700461762281; 0.7212876810899516; 0.2725771793960552; 0.1109031749048234; 0.5235134478374248; 0.1978375934159803; 0.3152673135823385; 0.2934695194581322; ...
    0.4117277861554913; 0.8740526018430829; 0.5853504664669779; 0.6177881565097348; 0.1656020010768847; 0.3862012569965104; 0.9149379300368918; 0.00710174119104715; ...
];
D3_vals = exposed_grid(D3_orig, lb_orig(3), ub_orig(3), centre_knots(3));
D5_vals = exposed_grid(D5_orig, lb_orig(5), ub_orig(5), centre_knots(5));
D9_vals = exposed_grid(D9_orig, lb_orig(9), ub_orig(9), centre_knots(9));
D11_vals = exposed_grid(D11_orig, lb_orig(11), ub_orig(11), centre_knots(11));
ProblemData = { ...
    [0; 286.6822988735987]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 832160.1057456257]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 240393.6212957841]; ... % x7 C
    K8_labels; ... % x8 K
    {D9_vals}; ... % x9 D
    [0; 627.5816569706712]; ... % x10 C
    {D11_vals}; ... % x11 D
    K12_labels; ... % x12 K
};
x_anchor = {143.3411494367993, 'k2_22', 0.5, 416080.0528728128, 0.5, 'k6_41', 120196.8106478921, 'k8_35', 0.5, 313.7908284853356, 0.5, 'k12_10'};
anchors_set = [ ...
    0.5 0 1 0 0.25 0.75 1; ...
    0.5 0 1 0 0.25 0.75 1; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5; ...
    0.5 0 1 0.5 0.5 0.5 0.5];

[x_anchor, anchors_set] = move_anchors(x_anchor, anchors_set, var_types, ProblemData, {[], K2_embed, [], [], [], K6_embed, [], K8_embed, [], [], [], K12_embed}, lb_orig, ub_orig, centre_knots);
PB = struct();
PB.name = 'DTLZ2_mix';
PB.problem = 'DTLZ2';
PB.source = 'MOModels_Matlab';
PB.type = 'MOO_MIXED';
PB.nvar = 12; PB.n = 12; PB.nobj = 3; PB.m = 3;
PB.var_types = var_types;
PB.type_counts = struct('C', 4, 'D', 4, 'K', 4);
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
PB.D11_vals = D11_vals; PB.D11_orig = D11_orig;
PB.K12_labels = K12_labels; PB.K12_embed = K12_embed;
PB.pareto_front_known = true;
PB.pareto_set_known = true;
PB.pf_type = 'sphere';
PB.pf_expression = 'sum(f_i^2) = 1, f_i >= 0, only the points that the values of x2 give';
PB.ps_expression = 'x1 in [0,1], x2 any of the values of the file, x_i = 0.5 for i = m..n';
PB.ideal_point = [0;0;0];
PB.nadir_point = [1;1;1];
PB.reference_point_default = [1.1;1.1;1.1];
PB.continuous_front = 'part';
PB.pareto_note = 'DTLZ2_mix: The front is a union of slices of the continuous one, one for each value of x2. The ideal and nadir points are the same.';
PB.core = @(xh) DTLZ2_orig(xh);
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
if ~iscell(xr) || numel(xr) ~= 12
    error('DTLZ2_mix: input must be a cell array with exactly 12 entries.');
end
xh = zeros(12,1);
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
xh(11) = from_grid(xr{11}, PB.D11_vals, PB.D11_orig, 'x11');
xh(12) = check_K(xr{12}, PB.K12_labels, PB.K12_embed, 'x12');
end

function xr = encode(xo, PB)
% Point in the original coordinates -> cell array for this file (inverse of decode)
if ~isnumeric(xo) || numel(xo) ~= 12, error('DTLZ2_mix: the point must have 12 numbers.'); end
xr = cell(1, 12);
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
xr{11} = PB.D11_vals(level_of(xo(11), PB.D11_orig, 'x11'));
xr{12} = PB.K12_labels{level_of(xo(12), PB.K12_embed, 'x12')};
end

function k = level_of(v, grid, name)
[d, k] = min(abs(grid(:) - v));
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('DTLZ2_mix: %s=%.16g is not one of its original values.', name, v); end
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
    error('DTLZ2_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('DTLZ2_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('DTLZ2_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('DTLZ2_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('DTLZ2_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('DTLZ2_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = DTLZ2_orig(x)
%###############################################################################
%
%   As described by K. Deb, L. Thiele, M. Laumanns and E. Zitzler in "Scalable
%   Multi-Objective Optimization Test Problems", Congress on Evolutionary 
%   Computation (CEC'2002): 825-830, 2002.
%
%   Example DTLZ2.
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
% - Number of variables: n >= M (default n = 12 for M = 3)
% - Number of objectives: M >= 2 (default M = 3)
%   Bounds: x1 in [0,1], x2 in [0,1], x3 in [0,1], x4 in [0,1], x5 in [0,1], x6 in [0,1], x7 in [0,1], x8 in [0,1], x9 in [0,1], x10 in [0,1], x11 in [0,1], x12 in [0,1]
%
%
% Fixed parameters for DTLZ2
M = 3;  % Number of objectives (fixed)
n = length(x);
% Check minimum dimension
if n < M
    error('DTLZ2 requires n >= M, but n = %d and M = %d', n, M);
end
% Calculate k (number of variables in g function)
k = n - M + 1;
% Ensure x is a column vector
x = x(:);
% Initialize objectives
f = zeros(M, 1);
% Calculate g(x)
gx = 0;
for i = M:n
    gx = gx + (x(i) - 0.5)^2;
end
% Calculate objectives
% f1
prod_term = 1;
for j = 1:(M-1)
    prod_term = prod_term * cos(0.5*pi*x(j));
end
f(1) = (1 + gx) * prod_term;
% f2 to fM
for i = 2:M
    prod_term = 1;
    for j = 1:(M-i)
        prod_term = prod_term * cos(0.5*pi*x(j));
    end
    f(i) = (1 + gx) * prod_term * sin(0.5*pi*x(M-i+1));
end
end

