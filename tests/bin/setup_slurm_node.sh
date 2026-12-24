#!/bin/bash
#
# A one-node Slurm for tests/bin/test_slurm_profile.sh, on a throw-away Ubuntu
# machine only (a CI runner, a docker container): installs slurm-wlm and munge
# with apt, writes /etc/slurm/slurm.conf and starts the daemons. Needs root.
#
# The node declares more CPUs and memory than the machine has, so the
# pipeline's real requests (16 CPUs, 128 GB) are accepted; the stub tasks use
# next to nothing. Partitions: main (default, 3 days), short (8 h), long and
# download (10 days). Jobs over their memory request are killed.
#
set -euo pipefail

[ "$(id -u)" -eq 0 ] || { echo "run as root (sudo)" >&2; exit 1; }
[ "${CI:-}" = true ] || [ -f /.dockerenv ] || { echo "only for a CI runner or a container: it replaces the machine's Slurm" >&2; exit 1; }

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq slurm-wlm munge > /dev/null
systemctl stop slurmctld slurmd 2> /dev/null || true

host=$(hostname -s)
mkdir -p /etc/slurm /var/spool/slurmctld /var/spool/slurmd /var/log/slurm
cat > /etc/slurm/slurm.conf <<EOF
ClusterName=test
SlurmctldHost=${host}
SlurmUser=root
AuthType=auth/munge
MpiDefault=none
ProctrackType=proctrack/linuxproc
TaskPlugin=task/none
ReturnToService=2
StateSaveLocation=/var/spool/slurmctld
SlurmdSpoolDir=/var/spool/slurmd
SlurmctldLogFile=/var/log/slurm/slurmctld.log
SlurmdLogFile=/var/log/slurm/slurmd.log
SlurmctldPidFile=/run/slurmctld.pid
SlurmdPidFile=/run/slurmd.pid
SlurmdParameters=config_overrides
SelectType=select/cons_tres
SelectTypeParameters=CR_Core_Memory
SchedulerParameters=sched_interval=2,bf_interval=2
JobAcctGatherType=jobacct_gather/linux
JobAcctGatherFrequency=2
JobAcctGatherParams=OverMemoryKill
KillWait=5
NodeName=${host} CPUs=64 RealMemory=600000 State=UNKNOWN
PartitionName=main Nodes=${host} Default=YES MaxTime=3-00:00:00 State=UP
PartitionName=short Nodes=${host} MaxTime=08:00:00 State=UP
PartitionName=long Nodes=${host} MaxTime=10-00:00:00 State=UP
PartitionName=download Nodes=${host} MaxTime=10-00:00:00 State=UP
EOF
# No cgroup is used (proctrack/linuxproc, jobacct_gather/linux), but slurmd 23.11
# loads a cgroup plugin all the same: v2 needs systemd or a writable tree, v1 is
# only loaded
echo "CgroupPlugin=cgroup/v1" > /etc/slurm/cgroup.conf

if ! pgrep -x munged > /dev/null; then
    mkdir -p /run/munge && chown munge: /run/munge
    su -s /bin/sh munge -c munged
fi
slurmctld
slurmd
for _ in $(seq 30); do
    if sinfo -h -p main -t idle -o %T 2> /dev/null | grep -q idle; then sinfo; exit 0; fi
    sleep 1
done
echo "the Slurm node did not come up" >&2
sinfo >&2 || true
tail -20 /var/log/slurm/*.log >&2
exit 1
