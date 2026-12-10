// Shared retry policy for every process. A process estimates a starting memory `baseMem` and time
// `baseTime` (in its script block, or inline), and declares:
//
//     include { oomMemoryOf ; paddedTime ; retryTimeOf ; retryErrorStrategy ; retryMaxRetries } from './retry.nf'
//
//     process EXAMPLE {
//         memory { oomMemoryOf(task, baseMem) }
//         time { retryTimeOf(task, baseTime) }
//         errorStrategy { retryErrorStrategy(task, baseMem, baseTime) }
//         maxRetries { retryMaxRetries() }
//         ...
//         script:
//         baseMem = 2.GB + 1.GB * someInputSize
//         baseTime = paddedTime(1.s * (60 + 100 * someInputSize / 2 ** 30))
//
// Time estimates are fits to the 99th percentile of realtime in past runs' traces, padded by
// paddedTime.
//
// Each failed attempt is classified by its exit status and by what Slurm wrote at the end of its
// .command.log, and retried only for a reason with budget left:
// - out of memory: retried with twice the memory, at most params.oom_max_retries times;
// - out of time: retried with twice the time, at most params.time_max_retries times;
// - cancelled by Slurm (preempted on owners, or killed when a node health check drains its node),
//   or vanished (never started, e.g. a wedged node): retried with the same resources, at most
//   params.preemptible_max_retries times. Slurm executor only.
// Anything else stops the run.
//
// Observed endings of .command.log on Sherlock:
// - out of memory: exit 137 (or 1, see wasOutOfMemory), "Detected N oom_kill event(s)";
// - time limit, job script exited on nextflow's --signal B:USR2@30: exit 140, no Slurm message;
// - time limit, job still running: no exit status, "CANCELLED AT ... DUE TO TIME LIMIT";
// - preempted on owners: exit 143 (sometimes 15), "CANCELLED AT ... DUE TO PREEMPTION";
// - node drained by a health check (e.g. NHC "15-minute load average too high"), nextflow aborting
//   the run, or scancel: exit 143, "CANCELLED AT ... DUE to SIGNAL Terminated".
//
// The budgets need no state carried between attempts: memory and time only ever double from their
// base, so the log base 2 of how far each has grown counts the retries spent on it, and the rest of
// the attempts were retried with the same resources.
//
// NOTE: these have to be called from inside a directive closure rather than returning a closure of
// their own. A bare `oomMemoryOf()` in a process body is intercepted by nextflow's ProcessConfig,
// which treats any unknown method call as a directive name and fails with "Unknown process
// directive". Keeping the closure at the call site also means `task` and `baseMem` resolve against
// the task context in the usual way, with no delegate juggling.
// NOTE: in memory and time closures, task.exitStatus and task.previousTrace describe the previous
// attempt; in errorStrategy they describe the attempt that just failed, as do task.workDir,
// task.memory, task.time and task.queue.

// Whether the end of the Slurm log of the job in workDir, its .command.log, contains text. Only
// the end is read, which is where Slurm writes its reports.
def slurmLogEndContains(workDir, text) {
    if (workDir == null) {
        return false
    }
    def logFile = java.nio.file.Paths.get(workDir.toString(), ".command.log")
    try {
        if (!java.nio.file.Files.exists(logFile)) {
            return false
        }
        // NOTE: a ByteBuffer rather than a byte array, which nextflow's script syntax cannot create
        java.nio.channels.FileChannel.open(logFile).withCloseable { log ->
            def tailSize = Math.min(log.size(), 65536L)
            def tail = java.nio.ByteBuffer.allocate(tailSize as int)
            // a read of a regular file fills the buffer, up to the end of the file
            log.read(tail, log.size() - tailSize)
            return new String(tail.array(), 0, tail.position(), "UTF-8").contains(text)
        }
    } catch (IOException _exception) {
        return false
    }
}

// Whether Slurm recorded killing processes of the job in workDir for running out of memory:
// "error: Detected N oom_kill event(s) in StepId=...".
def slurmReportedOutOfMemory(workDir) {
    slurmLogEndContains(workDir, "oom_kill")
}

// Whether Slurm recorded cancelling the job in workDir at its time limit:
// "*** JOB N ON NODE CANCELLED AT TIME DUE TO TIME LIMIT ***".
def slurmReportedTimeLimit(workDir) {
    slurmLogEndContains(workDir, "DUE TO TIME LIMIT")
}

// Whether Slurm recorded cancelling the job in workDir, for any reason but its time limit:
// "*** JOB N ON NODE CANCELLED AT TIME DUE TO PREEMPTION ***" or "... DUE to SIGNAL Terminated ***".
def slurmReportedCancellation(workDir) {
    slurmLogEndContains(workDir, "CANCELLED AT") && !slurmReportedTimeLimit(workDir)
}

// Whether the job script in workDir started running: nextflow's wrapper creates .command.begin
// first thing. A job stuck before then (e.g. on a wedged $SCRATCH mount) also ends at its time
// limit, but more time would not help it.
def taskStarted(workDir) {
    workDir != null && java.nio.file.Files.exists(
        java.nio.file.Paths.get(workDir.toString(), ".command.begin")
    )
}

// Whether an attempt ended without recording an exit status.
def noExitStatus(exitStatus) {
    exitStatus == null || exitStatus == Integer.MAX_VALUE
}

// Whether an attempt ran out of memory: killed with SIGKILL (137), or SIGBUS (135), which a job can
// get when it touches memory the kernel cannot provide. Or, when Slurm logged that it killed some of
// the job's processes for memory:
// - exit status 1: if the kill also takes out the memory monitor of nextflow's trace wrapper, the
//   wrapper exits 1 itself, hiding the task's 137;
// - exit status 140 or 143: a program whose workers were killed can wait for them until the time
//   limit. Without an OOM kill, either is only out of time, which more memory would not help.
def wasOutOfMemory(exitStatus, workDir) {
    exitStatus in [135, 137] || (exitStatus in [1, 140, 143] && slurmReportedOutOfMemory(workDir))
}

// Whether an attempt was cancelled by Slurm: preempted, or killed when a node health check drained
// its node. Usually exit status 143 (SIGTERM), but it has been seen as 15, likely from how apptainer
// passes on the signal; and a job killed before its script could record anything has no exit
// status at all.
// NOTE: a job cancelled by hand, or by nextflow aborting the run, ends the same way, and is counted
// too. Neither is retried in practice: when nextflow aborts the run (or its own job is cancelled),
// it kills the remaining tasks without evaluating their errorStrategy, and the runs are stopped by
// cancelling nextflow, not its tasks. Telling them apart would need sacct ("CANCELLED by <uid>").
def wasCancelled(exitStatus, workDir) {
    (exitStatus in [15, 143] || noExitStatus(exitStatus)) && slurmReportedCancellation(workDir)
}

// Whether an attempt, by its trace record, ran for at least 95% of the time it requested.
def ranToTimeLimit(trace) {
    def realtime = trace?.get("realtime")
    def time = trace?.get("time")
    realtime != null && time && (realtime as long) >= 0.95 * (time as long)
}

// Whether an attempt ran out of time. Nextflow has Slurm send the job SIGUSR2 30 s before its time
// limit (--signal B:USR2@30), on which the job script exits 140. A job still running at the limit is
// cancelled before it records an exit status, with Slurm's report in its log; it only counts when
// the job script had started (see taskStarted). The local executor instead stops a task that
// exceeds its time with SIGTERM (143), as does a cancellation by hand, so a 143 only counts when the
// attempt ran to its time limit (trace: the attempt's trace record). Never when the attempt also ran
// out of memory or was cancelled.
def wasOutOfTime(exitStatus, workDir, trace = null) {
    !wasOutOfMemory(exitStatus, workDir) && !wasCancelled(exitStatus, workDir) && (
        exitStatus == 140
        || (exitStatus == 143 && ranToTimeLimit(trace))
        || (noExitStatus(exitStatus) && slurmReportedTimeLimit(workDir) && taskStarted(workDir))
    )
}

// Whether an attempt ended without an exit status and was not cancelled or out of time: its node
// failed, or it never started (nextflow: "terminated for an unknown reason").
def vanished(exitStatus, workDir, trace = null) {
    noExitStatus(exitStatus) && !wasCancelled(exitStatus, workDir)
        && !wasOutOfTime(exitStatus, workDir, trace)
}

// Memory for this attempt: the estimate on the first, then twice the last attempt's when it ran out
// of memory, or the same when it failed otherwise.
def oomMemoryOf(task, baseMem) {
    if (!task.previousTrace) {
        return baseMem
    }
    def previous = task.previousTrace.memory as long
    def previousOom = wasOutOfMemory(task.exitStatus, task.previousTrace.get("workdir"))
    return (previousOom ? 2 * previous : previous).B
}

// Time to request for a task estimated to take estimate: twice that, or 30 minutes more, whichever
// is longer. Fitted estimates leave out slow nodes and contention, which matter most for short tasks.
def paddedTime(estimate) {
    def estimateMs = estimate.toMillis()
    nextflow.util.Duration.of(Math.max(2 * estimateMs, estimateMs + 30.min.toMillis()))
}

// Time for this attempt: the estimate on the first, then twice the last attempt's when it ran out
// of time, or the same when it failed otherwise. No limit on the local executor, which has no queue
// to schedule against.
def retryTimeOf(task, baseTime) {
    if (task.executor == "local") {
        return null
    }
    if (!task.previousTrace) {
        return baseTime
    }
    def previous = task.previousTrace.time as long
    def previousTimeout = wasOutOfTime(
        task.exitStatus, task.previousTrace.get("workdir"), task.previousTrace
    )
    return (previousTimeout ? 2 * previous : previous).ms
}

// How many times a resource has doubled from base to reach current: the retries spent on it.
def doublingsOf(current, base) {
    if (current == null || base == null || base <= 0) {
        return 0
    }
    Math.max(0, Math.round(Math.log((current as double) / (base as double)) / Math.log(2.0))) as int
}

// Retry the attempt that just failed, if the reason for its failure has budget left (see the top of
// this file); otherwise stop the run. Out of memory or time is not retried when the attempt already
// had the most of that resource the profile allows (resourceLimits): the next attempt would get the
// same again.
def retryErrorStrategy(task, baseMem, baseTime) {
    def exitStatus = task.exitStatus
    def workDir = task.workDir
    // NOTE: in errorStrategy, previousTrace is the attempt that just failed
    def trace = task.previousTrace

    def oomRetries = doublingsOf(task.memory?.toBytes(), baseMem?.toBytes())
    def timeRetries = doublingsOf(task.time?.toMillis(), baseTime?.toMillis())
    def sameResourceRetries = Math.max(0, task.attempt - 1 - oomRetries - timeRetries)

    if (wasOutOfMemory(exitStatus, workDir)) {
        def ceiling = task.resourceLimits?.memory
        // with no memory request, there is nothing to double
        def atCeiling = task.memory == null || (ceiling && task.memory >= ceiling)
        return !atCeiling && oomRetries < params.oom_max_retries ? "retry" : "terminate"
    }
    if (wasCancelled(exitStatus, workDir)) {
        return task.executor != "local" && sameResourceRetries < params.preemptible_max_retries ?
            "retry" :
            "terminate"
    }
    if (wasOutOfTime(exitStatus, workDir, trace)) {
        def ceiling = task.resourceLimits?.time
        // with no time limit (as on the local executor), more time would not help
        def atCeiling = task.time == null || (ceiling && task.time >= ceiling)
        return !atCeiling && timeRetries < params.time_max_retries ? "retry" : "terminate"
    }
    if (vanished(exitStatus, workDir, trace)) {
        return task.executor != "local" && sameResourceRetries < params.preemptible_max_retries ?
            "retry" :
            "terminate"
    }
    return "terminate"
}

// Upper bound on retries for nextflow, which stops a task that reaches it whatever errorStrategy
// says: room for every budget, so that retryErrorStrategy alone decides.
def retryMaxRetries() {
    params.oom_max_retries + params.time_max_retries + params.preemptible_max_retries
}
