%% STN Pre-movement Initiation Beta Desynchronization Analysis (Repetitive Wrist Flexion/Extension (rWFE))

dataDir='C:\Users\seog\Desktop\Data';
subjects={'Pt1','Pt2','Pt3','Pt4','Pt5','Pt6','Pt7','Pt8','Pt9','Pt10','Pt11','Pt12','Pt13','Pt14','Pt15','Pt16'};
months={'0Month','1Month','3Month','6Month','9Month','12Month'};
tasks={'rWFE'};
samp_freq_lfp=422;
STNlabel={'Left','Right'};
hands={'Left','Right'};
lfp_synctimept=[0,0];
movprepwin=[0 0.5];
restwin=[5 10];

tot_all=cell(length(subjects),length(months),length(tasks));
tot_beta=cell([length(subjects),3]);
tot_mvonset_pt=cell([length(subjects),1]);

for s=1:length(subjects)
    sub_beta=nan([length(months),length(tasks)]);
    sub_beta_1=nan([length(months),length(tasks)]);
    sub_beta_2=nan([length(months),length(tasks)]);
    sub_RESTbeta_1=nan([length(months),length(tasks)]);
    sub_RESTbeta_2=nan([length(months),length(tasks)]);
    sub_mvonset_t=nan([length(months),length(tasks)]);

    subject_temp=subjects{s};
    lfp_datapath= fullfile(dataDir,subject_temp,'LFP');
    ced_datapath= fullfile(dataDir,subject_temp,'CED');

    for m=1:length(months)
        for t=1:length(tasks)
            for h=1:length(hands)
                filename=[months{m} '_' tasks{t} '_' hands{h}];
                try
                    readtable(fullfile(lfp_datapath,filename));
                catch
                    disp(['No such file:' subjects{s} '_' filename]);
                    continue
                end

                % Load LFP & MOTUS Data
                lfp_data_temp = readtable(fullfile(lfp_datapath,filename));
                lfp_data = lfp_data_temp.data;
                lfp_data_t = lfp_data_temp.time;
                ced_datatemp = readSMRfile(fullfile(ced_datapath,[filename '.smr']));


                % MOTUS Data Preprocessing
                angvel_time=ced_datatemp.motus.time;
                motus_fs=ced_datatemp.motus.samp_freq;
                angvelbaselineind=motus_fs*2:motus_fs*12;
                angvel_temp=ced_datatemp.motus.raw_data;
                angvel_temp=angvel_temp-mean(angvel_temp(angvelbaselineind));
                angvel=filter_lowpass(angvel_temp,4,motus_fs,8);


                % MOTUS Movement Onset Detection
                motus_flg=1;
                moveonsetpt_temp=1;
                motus_th=mean(angvel(angvelbaselineind))+(4*std(angvel(angvelbaselineind)));

                while motus_flg
                    motus_seg_temp=mean(angvel(moveonsetpt_temp:moveonsetpt_temp+2));
                    if motus_seg_temp>motus_th
                        moveonsetpt_ind=moveonsetpt_temp+1;
                        motus_flg=0;
                    end
                    moveonsetpt_temp=moveonsetpt_temp+1;
                end
                motus_mvonset_t=angvel_time(moveonsetpt_ind); % This can be manually switched to the value obtained from "manual_onsetDetect.m"
                sub_mvonset_t(m,t)=motus_mvonset_t;

                % LFP analysis
                [movontime_min,movontime_ind]=min(abs(lfp_data_t-motus_mvonset_t));
                for b=1:length(STNlabel)
                    PSD_Rest = getabs_PSDWelch_withConflim_and_allEst_GS(lfp_data(movontime_ind-floor(restwin(2)*samp_freq_lfp):movontime_ind-floor(restwin(1)*samp_freq_lfp),b), samp_freq_lfp); % Rest(sit)
                    Fw_Rest = PSD_Rest(:,1); % frequencies
                    Pw_Rest = PSD_Rest(:,2); % power
                    conf_lim_Rest=PSD_Rest(:,5:6); % lower and upper confidence intervals of power
                    Pw_Rest_log=10*log10(Pw_Rest);

                    PSD_Mov = getabs_PSDWelch_withConflim_and_allEst_GS(lfp_data(movontime_ind-floor(movprepwin(2)*samp_freq_lfp):movontime_ind-floor(movprepwin(1)*samp_freq_lfp),b), samp_freq_lfp); % premove of stand from sit
                    Fw_Mov = PSD_Mov(:,1); % frequencies
                    Pw_Mov = PSD_Mov(:,2); % power
                    conf_lim_Mov=PSD_Mov(:,5:6); % lower and upper confidence intervals of power
                    Pw_Mov_log=10*log10(Pw_Mov);

                    blow = find((Fw_Rest>=13));
                    blow = blow(1);
                    bhigh = find((Fw_Rest<=30));
                    bhigh = bhigh(end);

                    Pw_Rest_b_nf=mean(Pw_Rest(blow:bhigh));
                    Pw_Mov_b_norm=Pw_Mov(blow:bhigh)/Pw_Rest_b_nf;
                    Pw_Mov_b_norm_log=10*log10(Pw_Mov_b_norm);

                    side_beta(b)=mean(Pw_Mov_b_norm_log);
                    side_RESTbeta(b)=mean(10*log10(Pw_Rest(blow:bhigh)));
                end
                tot_all{s,m,t}=side_beta;
                sub_beta(m,t)=mean(side_beta);
                sub_beta_1(m,t)=side_beta(1);
                sub_beta_2(m,t)=side_beta(2);
                sub_RESTbeta_1(m,t)=side_RESTbeta(1);
                sub_RESTbeta_2(m,t)=side_RESTbeta(2);
            end
        end
    end
    tot_beta{s,m,t}=sub_beta;
    tot_beta{s,2}=sub_beta_1;
    tot_beta{s,3}=sub_beta_2;
    tot_mvonset_pt{s}=sub_mvonset_t;
end
