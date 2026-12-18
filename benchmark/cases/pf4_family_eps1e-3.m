function mpc = pf4_family_eps1e-3
%% 4-bus analytic family at eps = 1e-3: all 20 solutions real
%% Lossless all-PV network; certified solution count in README.
mpc.version = '2';
mpc.baseMVA = 100;
%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin
mpc.bus = [
	1	3	0	0	0	0	1	1	0	110	1	1.1	0.9;
	2	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	3	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	4	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
];
%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin
mpc.gen = [
	1	0	0	9999	-9999	1	100	1	9999	-9999;
	2	0.000474341649025	0	9999	-9999	1	100	1	9999	-9999;
	3	0.000474341649025	0	9999	-9999	1	100	1	9999	-9999;
	4	0.000474341649025	0	9999	-9999	1	100	1	9999	-9999;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
	1	2	0	0.999500249875062	0	0	0	0	0	0	1	-360	360;
	1	3	0	0.999480270259465	0	0	0	0	0	0	1	-360	360;
	1	4	0	0.999490259967417	0	0	0	0	0	0	1	-360	360;
	2	3	0	1.00049024021771	0	0	0	0	0	0	1	-360	360;
	2	4	0	1.00048023051065	0	0	0	0	0	0	1	-360	360;
	3	4	0	1.00050025012506	0	0	0	0	0	0	1	-360	360;
];
