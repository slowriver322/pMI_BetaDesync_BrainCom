%% Acceleration Index Analysis (Sit-to-Stand (S2S) & Stand-to-Walk (S2W))

dataDir='C:\Users\seog\Desktop\Data';
subjects={'Pt1','Pt2','Pt3','Pt4','Pt5','Pt6','Pt7','Pt8','Pt9','Pt10','Pt11','Pt12','Pt13','Pt14','Pt15','Pt16'};
months={'0Month','1Month','3Month','6Month','9Month','12Month'};
tasks={'S2S','S2W'};
AI_total = nan([length(subjects),length(months),length(tasks)]);

for s=1:length(subjects)
    subject_temp=subjects{s};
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

            % APDM Data
            [apdm_table,apdm_datatemp] = loadAPDMData_GS_S2S(fullfile(apdm_datapath,[filename '.h5']));

            for i=1:length(apdm_datatemp.acc)
                sensorplc=apdm_datatemp.acc(i).placement;
                if contains(sensorplc,'Lumbar')
                    sensor_ind(1)=i;
                elseif contains(sensorplc,'Left Ankle')
                    sensor_ind(2)=i;
                elseif contains(sensorplc,'Right Ankle')
                    sensor_ind(3)=i;
                end
            end

            % APDM Data Preprocessing 
            acc_all=cell(length(sensor_ind));
            acc_time=apdm_datatemp.acc(sensor_ind(1)).time;
            for si=1:length(sensor_ind)
                acc_temp=sqrt(apdm_datatemp.acc(sensor_ind(si)).data(3,:).^2+apdm_datatemp.acc(sensor_ind(si)).data(2,:).^2+apdm_datatemp.acc(sensor_ind(si)).data(1,:).^2);  %apdm_datatemp.acc(sensor_ind(si)).data(3,:);
                accbaselineind=apdm_datatemp.samp_freq*2:apdm_datatemp.samp_freq*12;
                acc_temp=acc_temp-mean(acc_temp(accbaselineind));
                acc_all{si}=filter_lowpass(acc_temp,4,apdm_datatemp.samp_freq,8);
            end
            acc=acc_all{1};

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

            % Acceleration Index Analysis
            if strcmp(tasks{t},'S2S') 
                acc_t_zeroadj=acc_time-apdm_mvonset_t;
                zeropt=find(acc_t_zeroadj>0);
                preonsetbl=abs(mean(acc(zeropt(1)-apdm_datatemp.samp_freq*2:zeropt(1)-apdm_datatemp.samp_freq*1)));
                preonsetbl_st=std(acc(zeropt(1)-apdm_datatemp.samp_freq*3:zeropt(1)-apdm_datatemp.samp_freq*2));
                stpt=zeropt(1)-apdm_datatemp.samp_freq*2;
                mvonpt_ary=find(abs([acc(stpt:zeropt(1)+apdm_datatemp.samp_freq*5)])>(preonsetbl*4));
                mvonpt=stpt+mvonpt_ary(1);
                [acpk_min_val, acpk_min_ind]=min(acc(zeropt(1):zeropt(1)+apdm_datatemp.samp_freq*5.5));
                [acpk_val, acpk_ind]=max(acc(mvonpt:zeropt(1)+acpk_min_ind));
                mvoff_ary=find(acc(zeropt(1)+acpk_min_ind:zeropt(1)+acpk_min_ind+apdm_datatemp.samp_freq*2)>(0.2*acpk_min_val));

                if isempty(mvoff_ary)
                    mvoffpt=acpk_min_ind(1)+zeropt(1);
                else
                    mvoffpt=mvoff_ary(1)+zeropt(1)+acpk_min_ind;
                end

                sub_acpk_t=acc_t_zeroadj(mvoffpt)-acc_t_zeroadj(mvonpt);
                sub_acpk_val=acc(acpk_ind(1)+mvonpt)-acc(acpk_min_ind(1)+zeropt(1));
                AccInd=sub_acpk_val/sub_acpk_t;
            end

            if strcmp(tasks{t},'S2W') 
                acc_t_zeroadj=acc_time-apdm_mvonset_t;
                accLA=acc_all{2};
                accRA=acc_all{3};
                zeropt=find(acc_t_zeroadj>0);
                preonsetbl_LA=mean(accLA(zeropt(1)-apdm_datatemp.samp_freq*2:zeropt(1)-apdm_datatemp.samp_freq*1));
                preonsetbl_RA=mean(accRA(zeropt(1)-apdm_datatemp.samp_freq*2:zeropt(1)-apdm_datatemp.samp_freq*1));
                [pkV_LA,pkI_LA]=findpeaks(accLA(zeropt(1):zeropt(1)+apdm_datatemp.samp_freq*5),"MinPeakDistance",0.5*apdm_datatemp.samp_freq,"NPeaks",1,"MinPeakProminence",0.05);
                [pkV_RA,pkI_RA]=findpeaks(accRA(zeropt(1):zeropt(1)+apdm_datatemp.samp_freq*5),"MinPeakDistance",0.5*apdm_datatemp.samp_freq,"NPeaks",1,"MinPeakProminence",0.05);
                stpt=zeropt(1)-apdm_datatemp.samp_freq*2;
                stepRorL=pkI_LA>pkI_RA;

                if stepRorL
                    firststepI=pkI_RA;
                    firstsetpPkV=pkV_RA;
                    [~,stependI]=min(accRA(zeropt(1)+pkI_RA:zeropt(1)+pkI_LA));
                    stependI_adj=zeropt(1)+pkI_RA+stependI;
                    steponpt_ary=find(abs([accRA(stpt:zeropt(1)+pkI_RA)])>(preonsetbl_RA*4));
                    steponpt=stpt+steponpt_ary(1);
                    if steponpt<(zeropt(1)-apdm_datatemp.samp_freq)
                        steponpt=zeropt(1)-floor(apdm_datatemp.samp_freq*0.5);
                    end
                else
                    firststepI=pkI_LA;
                    firstsetpPkV=pkV_LA;
                    [~,stependI]=min(accLA(zeropt(1)+pkI_LA:zeropt(1)+pkI_RA));
                    stependI_adj=zeropt(1)+pkI_LA+stependI;
                    steponpt_ary=find(abs([accLA(stpt:zeropt(1)+pkI_LA)])>(preonsetbl_LA*4));
                    steponpt=stpt+steponpt_ary(1);
                    if steponpt<(zeropt(1)-apdm_datatemp.samp_freq)
                        steponpt=zeropt(1)-floor(apdm_datatemp.samp_freq*0.5);
                    end
                end
                AccInd=firstsetpPkV/(acc_t_zeroadj(stependI_adj)-acc_t_zeroadj(steponpt));
            end
            AI_total(s,m,t)=AccInd;
        end
    end
end