function varargout = I1_mix(varargin)
%I1_MIX  Self-contained mixed-variable MOO adaptation of I1.
%
% Source: I1, n=8, m=3, strategy=sobol_digit_oscillatory, kappa=1000000
% Variable pattern: C,K,D,C,D,K,C,K
% D variables: nonuniform sorted finite sets with injected anchors.
% K variables: labels with permuted nonuniform numeric embeddings; labels carry no ordinal information.
%
%   x1   C [0,603.31903009] -> orig [0,1]
%   x2   K labels {k2_1,...,k2_39}, 39 levels, permuted embedding in [0,1]
%   x3   D sorted nonuniform grid [0,...,1], 84 values
%   x4   C [0,110192.531244] -> orig [0,1]
%   x5   D sorted nonuniform grid [0,...,1], 114 values
%   x6   K labels {k6_1,...,k6_91}, 91 levels, permuted embedding in [0,1]
%   x7   C [0,947090.242004] -> orig [0,1]
%   x8   K labels {k8_1,...,k8_34}, 34 levels, permuted embedding in [0,1]
%
% Pareto front of this mixed problem: KNOWN (concave). See PB.pf_expression, PB.ps_expression and PB.pareto_note.
% Front of the continuous problem: not in this problem: none of its points can be reached.
%
% Usage:
%   PB = I1_mix()
%   F  = PB.func_F(xcell)       % recommended inside benchmark loops
%   F  = I1_mix(xcell)              % also valid; PB is memoized persistently
%   PD = I1_mix('ProblemData')
%   xo = PB.decode(xcell)       % original coordinates of a point; xcell = PB.encode(xo) is the inverse
%

persistent PB_cached
if isempty(PB_cached)
lb_orig = [0; 0; 0; 0; 0; 0; 0; 0];
ub_orig = [1; 1; 1; 1; 1; 1; 1; 1];
lb_C_work = [0; 0; 0; 0; 0; 0; 0; 0];
ub_C_work = [603.3190300901748; 1; 1; 110192.531243521; 1; 1; 947090.2420044818; 1];
var_types = {'C', 'K', 'D', 'C', 'D', 'K', 'C', 'K'};
K2_labels = { ...
    'k2_1', 'k2_2', 'k2_3', 'k2_4', 'k2_5', 'k2_6', 'k2_7', 'k2_8', 'k2_9', 'k2_10', ...
    'k2_11', 'k2_12', 'k2_13', 'k2_14', 'k2_15', 'k2_16', 'k2_17', 'k2_18', 'k2_19', 'k2_20', ...
    'k2_21', 'k2_22', 'k2_23', 'k2_24', 'k2_25', 'k2_26', 'k2_27', 'k2_28', 'k2_29', 'k2_30', ...
    'k2_31', 'k2_32', 'k2_33', 'k2_34', 'k2_35', 'k2_36', 'k2_37', 'k2_38', 'k2_39'};
K2_embed  = [ ...
    0.4022123515713952; 0.0008530831378348473; 0.07620499056648354; 0.4805058100724487; 0.007692143516783529; 0; 0.2996858064080922; 0.6134616710990864; ...
    0.05103425890059982; 0.2693604333590938; 0.6620325092489989; 0.7657178460704521; 0.2409049232162137; 0.1074331698339802; 0.04059937688478518; 0.03152836072504208; ...
    0.2142847958876969; 0.1254317052296445; 0.1450764030702054; 0.3660794825723194; 0.5; 0.01724863229989811; 0.06288605607634637; 0.004502599795680177; ...
    0.002257409661473449; 0.5670356699013791; 0.5227265548210939; 0.1664076855615778; 0.09103882707891367; 0.0001616290305783689; 0.9380014416871523; 0.01191467962467751; ...
    0.7127755991365173; 0.820885670379074; 0.4403443233956707; 0.8783050300476408; 0.02376486419777764; 0.3319145938801874; 1; ...
];
D3_vals = [ ...
    0; 0.0003512848609327859; 0.00122324493424975; 0.00253791862099119; 0.004259586266241; 0.006365103084048265; 0.008837545940414412; 0.01166368831854087; ...
    0.01483274089393815; 0.01833563481691355; 0.02216457630102446; 0.02631275166823406; 0.03077412238633257; 0.03554327713997371; 0.04061532174326472; 0.04598579511408389; ...
    0.05165060376177324; 0.05760596977448006; 0.06384838887302448; 0.07037459611818937; 0.07718153753630706; 0.08426634639039053; 0.09162632314660879; 0.09925891841547485; ...
    0.1071617183134627; 0.1153324318132591; 0.1237688797423775; 0.13246898515915; 0.1414307648882097; 0.1506523220387117; 0.1601318393607435; 0.1698675733208143; ...
    0.1798578487975864; 0.1901010543153059; 0.2005956377455725; 0.211340102418838; 0.2223330035958458; 0.2335729452565003; 0.245058577169708; 0.2567885922127728; ...
    0.2687617239131723; 0.2934324612682432; 0.306127717766653; 0.3190613889121319; 0.3322323808979912; 0.3456396293550227; 0.3592820979307456; 0.3731587769662622; ...
    0.3872686822621051; 0.4016108539253783; 0.4161843552913089; 0.4309882719130278; 0.4460217106140221; 0.4612837985982558; 0.4767736826134352; 0.4924905281633306; ...
    0.5; 0.5084335187654473; 0.5246018552506782; 0.5409947551018764; 0.5576114518285591; 0.5744511943751904; 0.5915132465607222; 0.6087968865472562; ...
    0.6263014063358719; 0.6440261112878317; 0.6619703196695067; 0.6801333622195066; 0.6985145817366135; 0.7171133326872265; 0.7359289808311201; 0.7549609028644144; ...
    0.7742084860787309; 0.7936711280355832; 0.8133482362551245; 0.8332392279184285; 0.8533435295825439; 0.8736605769076136; 0.8941898143953925; 0.9149306951385532; ...
    0.9358826805801981; 0.9570452402830402; 0.9784178517077506; 1; ...
];
D5_vals = [ ...
    0; 0.0002015852732718196; 0.0007019606927959427; 0.00145638789384675; 0.002444369106100982; 0.003652622664108144; 0.005071437205463778; 0.006693222676340359; ...
    0.008511787608879414; 0.0105219278319171; 0.01271917087099014; 0.01509960668811571; 0.01765977006374965; 0.02039655570755882; 0.02330715508461797; 0.02638900819716288; ...
    0.02963976599026778; 0.03305726050431379; 0.0366394808041464; 0.04038455330015932; 0.04429072546560048; 0.04835635221973007; 0.05257988443155621; 0.05695985913061382; ...
    0.06149489110670917; 0.06618366565084574; 0.07102493224206442; 0.07601749902469415; 0.08116022795097719; 0.0864520304876408; 0.09189186380346474; 0.09747872736949274; ...
    0.1032116599151717; 0.1090897366930491; 0.1151120670122284; 0.1212777920069473; 0.1275860826117087; 0.1340361377185694; 0.1406271824956642; 0.1473584668489378; ...
    0.15422926401149; 0.1612388692469862; 0.1683865986553272; 0.1756717880702432; 0.1830937920397455; 0.1906519828814466; 0.198345749805695; 0.2061744981002749; ...
    0.2141376483711179; 0.2222346358340824; 0.2304649096533844; 0.2388279323227288; 0.2473231790855929; 0.255950137391476; 0.2647083063852403; 0.2735971964269497; ...
    0.2917652344844325; 0.3010434553564376; 0.3104505422073955; 0.3199860551857479; 0.3296495632973008; 0.3394406440836049; 0.3493588833170452; 0.3594038747115227; ...
    0.3695752196476966; 0.3798725269118389; 0.3902954124474327; 0.4008434991187064; 0.411516416485365; 0.4223138005878325; 0.4332352937423687; 0.4442805443454754; ...
    0.4554492066870454; 0.4667409407717499; 0.4781554121481916; 0.4896922917453891; 0.5; 0.5013512557161828; 0.5131319852871842; 0.5250341666149138; ...
    0.537057490647797; 0.5492016529937082; 0.5614663537927759; 0.5738512975951746; 0.5863561932436538; 0.5989807537605628; 0.6117246962391503; 0.6245877417389266; ...
    0.6375696151848954; 0.6506700452704646; 0.6638887643638652; 0.6772255084179135; 0.6906800168829594; 0.7042520326228772; 0.7179413018339599; 0.7317475739665859; ...
    0.7456706016495362; 0.7597101406168461; 0.7738659496370777; 0.7881377904449151; 0.8025254276749767; 0.8170286287977561; 0.8316471640576006; 0.8463808064126424; ...
    0.8612293314766044; 0.8761925174624037; 0.8912701451274794; 0.9064619977207792; 0.9217678609313358; 0.9371875228383734; 0.9527207738628855; 0.9683674067206238; ...
    0.9841272163764511; 1; ...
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
    'k6_91'};
K6_embed  = [ ...
    0.01149543110565482; 0.2324280664760218; 0.03784118986858917; 0.08359454250414387; 0.003981071705534973; 0.06067324912662532; 0.6251354172575899; 0.666454644390716; ...
    0.377903555740975; 0.6456022116492058; 0.7093246032323672; 0.3066821026226881; 0.1698800072044377; 0.04191070413949605; 0.9218583284399169; 0.0002850420866935585; ...
    0.06600444327817984; 0.7997812586749317; 0.3483735402068763; 0.02392360480286717; 0.09000184928308985; 0.001504461153181454; 0.02705764328423417; 0.05078716988878365; ...
    0.3931964438887149; 0.09668684261763794; 0.03041895460103605; 0.7765725275664881; 0.1605522049340344; 0.7537614912817806; 0.009622369345825929; 0.4579415326240115; ...
    0.19972699753865; 0.006444072557211998; 0.7313461785433295; 0.2805950881529639; 0.01356553727584964; 0.1036528585905691; 0.00794059357229376; 0.8966320535536475; ...
    0.2212060226325093; 0.1184410135312149; 0.1343918815190893; 0.02101222243523014; 0.01583820411792356; 0.2439753713764724; 0; 0.1262695431663506; ...
    0.04622468902698076; 0.2680562897360678; 0.9735404329565609; 0.002177976920752494; 0.2934695194581322; 0.0009712834478342614; 0.5470830675379204; 0.4248496805467504; ...
    0.5103162148065082; 0.005126464772080319; 0.4088443798596761; 0.003000778545663744; 0.8233896413354173; 0.847399618009957; 0.179516511827264; 0.9474938298817226; ...
    0.5; 0.5660281291361382; 0.4750326084529071; 0.2103065681048885; 0.07746152495974765; 0.01831873113989218; 0.4412146405266351; 0.05560207655106707; ...
    0.8718131171683238; 2.040882385355076e-05; 0.0001077184180973231; 0.1109031749048234; 0.6876947640870741; 0.1428110974416723; 0.3202353287795068; 0.0005685412192614395; ...
    0.5853504664669779; 0.5285131470833478; 0.03401201886734298; 0.3341316620288669; 0.4924900989364956; 1; 0.6050521961549256; 0.07159933499747269; ...
    0.2558505765526843; 0.1515302129197665; 0.3629633756190181; ...
];
K8_labels = { ...
    'k8_1', 'k8_2', 'k8_3', 'k8_4', 'k8_5', 'k8_6', 'k8_7', 'k8_8', 'k8_9', 'k8_10', ...
    'k8_11', 'k8_12', 'k8_13', 'k8_14', 'k8_15', 'k8_16', 'k8_17', 'k8_18', 'k8_19', 'k8_20', ...
    'k8_21', 'k8_22', 'k8_23', 'k8_24', 'k8_25', 'k8_26', 'k8_27', 'k8_28', 'k8_29', 'k8_30', ...
    'k8_31', 'k8_32', 'k8_33', 'k8_34'};
K8_embed  = [ ...
    0.05695954930832198; 0.006316994859440746; 0.6741333607022341; 0.7333676341535037; 0.2035372749094614; 0.2334643410396907; 1; 0.02419924632772747; ...
    0.9288091652562318; 0.7955318203769981; 0.6177881565097348; 0.03334129875737508; 0.5; 0.01079181656344869; 0; 0.377903555740975; ...
    0.0002267600501113848; 0.1069130181487709; 0.3379814397519426; 0.4204490259923919; 0.003167069220955598; 0.5135971026727086; 0.2658123693394165; 0.3006343036255583; ...
    0.04423322117541159; 0.5642902928476369; 0.07159933499747269; 0.1507250949164488; 0.1277243878567133; 0.08822700461762281; 0.01671589156406504; 0.00119684671987692; ...
    0.8606659260533844; 0.4656649221469998; ...
];
ProblemData = { ...
    [0; 603.3190300901748]; ... % x1 C
    K2_labels; ... % x2 K
    {D3_vals}; ... % x3 D
    [0; 110192.531243521]; ... % x4 C
    {D5_vals}; ... % x5 D
    K6_labels; ... % x6 K
    [0; 947090.2420044818]; ... % x7 C
    K8_labels; ... % x8 K
};
x_anchor = {301.6595150450874, 'k2_21', 0.5, 55096.26562176049, 0.5, 'k6_65', 473545.1210022409, 'k8_13'};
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
PB.name = 'I1_mix';
PB.problem = 'I1';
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
PB.pf_expression = 'sum((f_i-d)^2) = 1, f_i >= d, d = 0.01020438337438276';
PB.ps_expression = 'x5 = 0.3493588833170452, x6 = 0.3483735402068763, x7 = 0.35, x8 = 0.3379814397519426; x1 to x4 any of their values';
PB.ideal_point = [0.01020438337438276;0.01020438337438276;0.01020438337438276];
PB.nadir_point = [1.010204383374383;1.010204383374383;1.010204383374383];
PB.reference_point_default = [1.1;1.1;1.1];
PB.continuous_front = 'none';
PB.pareto_note = 'I1_mix: The distance variables cannot reach the optimum of the continuous problem with the values of x5, x6 and x8, and the smallest distance is d (rounded), whatever the position variables; the position variables still give the whole surface, so the front is the continuous one moved by (d,d,d).';
PB.core = @(xh) I1_orig(xh);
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
    error('I1_mix: input must be a cell array with exactly 8 entries.');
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
if ~isnumeric(xo) || numel(xo) ~= 8, error('I1_mix: the point must have 8 numbers.'); end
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
if ~(d <= 1e-10*max(1, max(abs(grid(:))))), error('I1_mix: %s=%.16g is not one of its original values.', name, v); end
end

function v = check_C(val, a, b, name)
if ~isnumeric(val) || ~isscalar(val) || ~isreal(val) || ~isfinite(val)
    error('I1_mix: %s must be a finite real scalar.', name);
end
if val < a || val > b
    error('I1_mix: %s=%g outside [%g,%g].', name, val, a, b);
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
    error('I1_mix: %s must be a finite real scalar.', name);
end
grid = grid(:);
[dmin, idx] = min(abs(grid - val));
if dmin > 1e-10 * max(1, max(abs(grid)))
    error('I1_mix: %s=%g not in grid.', name, val);
end
v = grid(idx);
end

function v = check_K(label, labels, embed, name)
if isstring(label), label = char(label); end
if ~(ischar(label) && isrow(label))
    error('I1_mix: %s must be a char vector or scalar string.', name);
end
idx = find(strcmp(label, labels), 1);
if isempty(idx)
    error('I1_mix: %s unknown label ''%s''.', name, label);
end
v = embed(idx);
end


% -------------------------------------------------------------------------
% Embedded original continuous MOO problem (top-level function renamed only)
% -------------------------------------------------------------------------
function f = I1_orig(z)
%###############################################################################
%
%   As described by Huband et al. in "A Scalable Multi-objective Test Problem
%   Toolkit", in C. A. Coello Coello et al. (Eds.): EMO 2005, LNCS 3410, 
%   pp. 280–295, 2005, Springer-Verlag Berlin Heidelberg 2005.
%
%   Example I1.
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
    error('I1 requires exactly %d variables, %d provided', n, length(z));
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
t1 = y;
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
w = ones(n, 1);
t3 = zeros(M, 1);
for i = 1:M
    if i <= M-1
        j_start = (i-1)*k/(M-1) + 1;
        j_end = i*k/(M-1);
        indices = round(j_start):round(j_end);
        t3(i) = sum(w(indices) .* t2(indices)) / sum(w(indices));
    else
        indices = (k+1):n;
        t3(i) = sum(w(indices) .* t2(indices)) / sum(w(indices));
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

