%% STN Pre-movement Initiation Beta Desynchronization Analysis (Sit-to-Stand (S2S) & Stand-to-Walk (S2W))

dataDir='C:\Users\seog\Desktop\Data';
subjects={'Pt1','Pt2','Pt3','Pt4','Pt5','Pt6','Pt7','Pt8','Pt9','Pt10','Pt11','Pt12','Pt13','Pt14','Pt15','Pt16'};
months={'0Month','1Month','3Month','6Month','9Month','12Month'};
tasks={'S2S','S2W'};
samp_freq_lfp=422;
STNside={'Left','Right'};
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
    apdm_datapath= fullfile(dataDir,subject_temp,'APDM');

    for m=1:length(months)
        for t=1:length(tasks)
            filename=[months{m} '_' tasks{t}];
            try
                readtable(fullfile(lfp_datapath,filename));
            catch
                disp(['No such file:' subjects{s} '_' filename]);
                continue
            end

            % Load LFP & APDM Data
            lfp_data_temp = readtable(fullfile(lfp_datapath,filename));
            lfp_data = lfp_data_temp.data;
            lfp_data_t = lfp_data_temp.time;
            [apdm_table,apdm_datatemp] = loadAPDMData_GS_S2S(fullfile(apdm_datapath,[filename '.h5']));

            for i=1:length(apdm_datatemp.acc)
                sensorplc=apdm_datatemp.acc(i).placement;
                if contains(sensorplc,'Lumbar')
                    sensor_ind(1)=i;
                elseif contains(sensorplc,'Left Ankle')
                    sensor_ind(2)=i;
                elseif contains(sensorplc,'Right Ankle')
                    sensor_ind(3)=i;
                    end0
            end

            % APDM (Lumbar) Data Preprocessing 
            acc_time=apdm_datatemp.acc(sensor_ind(1)).time;
            acc_temp=sqrt(apdm_datatemp.acc(sensor_ind(1)).data(1,:).^2+apdm_datatemp.acc(sensor_ind(1)).data(2,:).^2+apdm_datatemp.acc(sensor_ind(1)).data(3,:).^2);
            accbaselineind=apdm_datatemp.samp_freq*2:apdm_datatemp.samp_freq*12;
            acc_temp=acc_temp-mean(acc_temp(accbaselineind));
            acc=filter_lowpass(acc_temp,4,apdm_datatemp.samp_freq,8);

            % APDM Movement Onset Detection
            apdm_flg=1;
            moveonsetpt_temp=1;
            apdm_th=mean(acc(accbaselineind))+(4*std(acc(accbaselineind)));

            while apdm_flg
                apdm_seg_temp=mean(acc(moveonsetpt_temp:moveonsetpt_temp+2));
                if apdm_seg_temp>apdm_th
                    moveonsetpt_ind=moveonsetpt_temp+1;
                    apdm_flg=0;
                end
                moveonsetpt_temp=moveonsetpt_temp+1;
            end
            apdm_mvonset_t=acc_time(moveonsetpt_ind); % This can be manually switched to the value obtained from "manual_onsetDetect.m"
            sub_mvonset_t(m,t)=apdm_mvonset_t;

            % LFP analysis
            [movontime_min,movontime_ind]=min(abs(lfp_data_t-apdm_mvonset_t));
            for b=1:length(STNside)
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
    tot_beta{s,m,t}=sub_beta;
    tot_beta{s,2}=sub_beta_1;
    tot_beta{s,3}=sub_beta_2;
    tot_mvonset_pt{s}=sub_mvonset_t;
end
