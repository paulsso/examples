#!/usr/bin/env python3
# ============================================================================
#  audit.py — a policy-as-code auditor for workload manifests
# ============================================================================
#
#  A miniature, readable version of what Kyverno / OPA Gatekeeper /
#  Checkov / kube-score do: load Kubernetes manifests and enforce the
#  course's hardening rules against every workload. Schema validation
#  (kubeconform) checks that YAML has the right SHAPE; this checks that
#  it has the right POLICY — the two together are the CI gate.
#
#  Exit code 0: everything passes (pipeline proceeds).
#  Exit code 1: violations found (pipeline blocks the merge).
#
#  Usage:  python3 tools/audit.py [--profile baseline|extended|strict]
#                                 <dir-or-file> [...]
#
#  Each rule maps to a chapter of DOCUMENTATION.md; R-numbers appear in
#  the report.
#
#  Structure (THEORY.md Chapters 3 and 7): every rule implements one small
#  interface, Rule.check(ctx) -> messages. PodRule sees the pod spec once,
#  ContainerRule sees each container with the pod context, BundleRule sees
#  every object at once (cross-object policy: RBAC, NetworkPolicy).
#  Profiles are ordered sets of rules: baseline ⊂ extended ⊂ strict.
#  The default profile, `baseline`, is the original R01–R15 rule set.
# ============================================================================

import abc
import glob
import os
import sys

try:
    import yaml
except ImportError:                       # stdlib fallback, same results
    yaml = None
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import miniyaml

WORKLOAD_KINDS = {"Deployment", "StatefulSet", "DaemonSet", "Job"}


def get(obj, *path, default=None):
    """Safe nested lookup: get(d, 'a', 'b') -> d['a']['b'] or default."""
    for key in path:
        if not isinstance(obj, dict) or key not in obj:
            return default
        obj = obj[key]
    return obj


def parse_image(ref):
    """Split an OCI image reference into (registry/repository, tag, digest).

    The tag is the part after the last ':' only if that ':' comes after the
    last '/': in 'registry:5000/app' the ':' belongs to the registry port,
    and the image is NOT pinned."""
    digest = None
    if "@" in ref:
        ref, digest = ref.split("@", 1)
    slash, colon = ref.rfind("/"), ref.rfind(":")
    if colon > slash:
        return ref[:colon], ref[colon + 1:], digest
    return ref, None, digest


def effective(container_sc, pod_sc, *path):
    """A container-level securityContext field overrides the pod-level one
    when set (Kubernetes semantics), so policy must check the effective
    value, not either level alone."""
    value = get(container_sc, *path)
    return value if value is not None else get(pod_sc, *path)


class Context:
    """What a rule may look at: the workload document, its pod spec, and
    (for bundle rules) every object under review."""

    def __init__(self, doc, docs=()):
        self.doc = doc
        self.docs = list(docs)
        self.pod = get(doc, "spec", "template", "spec", default={}) or {}
        self.pod_sc = get(self.pod, "securityContext", default={}) or {}
        self.containers = get(self.pod, "containers", default=[]) or []


class Rule(abc.ABC):
    """One policy rule. Subclasses set `id` and implement check()."""
    id = "R00"
    chapter = 0

    @abc.abstractmethod
    def check(self, ctx):
        """Yield one human-readable message per violation."""


class PodRule(Rule):
    """A rule over the pod spec as a whole."""


class ContainerRule(Rule):
    """A rule evaluated once per container."""

    def check(self, ctx):
        for c in ctx.containers:
            sc = get(c, "securityContext", default={}) or {}
            for message in self.check_container(ctx, c, sc):
                yield f"[{c.get('name', '?')}] {message}"

    @abc.abstractmethod
    def check_container(self, ctx, container, sc):
        """Yield messages for one container (without the name prefix)."""


class BundleRule(Rule):
    """A rule over every object at once (cross-object policy). Runs once
    per audit, not once per workload."""


# ---- pod-level rules -------------------------------------------------------

class R01HostNetwork(PodRule):
    id, chapter = "R01", 3

    def check(self, ctx):
        if get(ctx.pod, "hostNetwork", default=False):
            yield "hostNetwork: true shares the node's network namespace"


class R02HostPIDIPC(PodRule):
    id, chapter = "R02", 3

    def check(self, ctx):
        if get(ctx.pod, "hostPID", default=False) or \
                get(ctx.pod, "hostIPC", default=False):
            yield "hostPID/hostIPC break process isolation from the node"


class R03HostPath(PodRule):
    id, chapter = "R03", 3

    def check(self, ctx):
        for volume in get(ctx.pod, "volumes", default=[]) or []:
            if "hostPath" in volume:
                yield (f"hostPath volume '{volume.get('name')}' mounts the "
                       f"node's filesystem")


class R04TokenAutomount(PodRule):
    id, chapter = "R04", 4

    def check(self, ctx):
        if get(ctx.pod, "automountServiceAccountToken", default=True):
            yield ("API token auto-mounted; set "
                   "automountServiceAccountToken: false unless the app "
                   "calls the API")


class R05DedicatedSA(PodRule):
    id, chapter = "R05", 4

    def check(self, ctx):
        if not get(ctx.pod, "serviceAccountName"):
            yield "no dedicated ServiceAccount (runs as 'default')"


# ---- container-level rules -------------------------------------------------

class R06ImagePinned(ContainerRule):
    id, chapter = "R06", 2

    def check_container(self, ctx, c, sc):
        image = c.get("image", "")
        _, tag, digest = parse_image(image)
        if not digest and (tag is None or tag == "latest"):
            yield (f"image '{image}' is not pinned "
                   f"(missing tag or :latest)")


class R07Privileged(ContainerRule):
    id, chapter = "R07", 3

    def check_container(self, ctx, c, sc):
        if get(sc, "privileged", default=False):
            yield "privileged: true — full kernel access"


class R08RunAsNonRoot(ContainerRule):
    id, chapter = "R08", 3

    def check_container(self, ctx, c, sc):
        if effective(sc, ctx.pod_sc, "runAsNonRoot") is not True:
            yield "does not require runAsNonRoot"


class R09NoEscalation(ContainerRule):
    id, chapter = "R09", 3

    def check_container(self, ctx, c, sc):
        if get(sc, "allowPrivilegeEscalation", default=True):
            yield "allowPrivilegeEscalation not disabled"


class R10DropAll(ContainerRule):
    id, chapter = "R10", 3

    def check_container(self, ctx, c, sc):
        drops = [d.upper() for d in get(sc, "capabilities", "drop",
                                        default=[]) or []]
        if "ALL" not in drops:
            yield "does not drop ALL capabilities"


class R11ReadOnlyRoot(ContainerRule):
    id, chapter = "R11", 8

    def check_container(self, ctx, c, sc):
        if not get(sc, "readOnlyRootFilesystem", default=False):
            yield "root filesystem is writable"


class R12Seccomp(ContainerRule):
    id, chapter = "R12", 3

    def check_container(self, ctx, c, sc):
        if effective(sc, ctx.pod_sc, "seccompProfile", "type") != \
                "RuntimeDefault":
            yield "no seccomp profile (RuntimeDefault)"


class R13Resources(ContainerRule):
    id, chapter = "R13", 9

    def check_container(self, ctx, c, sc):
        if not (get(c, "resources", "requests") and
                get(c, "resources", "limits")):
            yield "resource requests/limits not set"


class R14Readiness(ContainerRule):
    id, chapter = "R14", 8

    def check_container(self, ctx, c, sc):
        if ctx.doc.get("kind") != "Job" and not get(c, "readinessProbe"):
            yield "no readiness probe"


class R15Liveness(ContainerRule):
    id, chapter = "R15", 8

    def check_container(self, ctx, c, sc):
        if ctx.doc.get("kind") != "Job" and not get(c, "livenessProbe"):
            yield "no liveness probe"


# ---- extended rules: secrets, RBAC, network (bundle-level) ----------------

class X01SecretInEnv(ContainerRule):
    id, chapter = "X01", 6

    def check_container(self, ctx, c, sc):
        for e in c.get("env", []) or []:
            if get(e, "valueFrom", "secretKeyRef"):
                yield (f"secret exposed as env var '{e.get('name')}' "
                       f"(mount it as a file)")
        for src in c.get("envFrom", []) or []:
            if "secretRef" in src:
                yield "whole Secret exposed via envFrom (mount it as a file)"


class X02RBACWildcards(BundleRule):
    id, chapter = "X02", 4
    DANGEROUS_SUBJECTS = {"system:authenticated", "system:unauthenticated",
                          "system:anonymous"}

    def check(self, ctx):
        for d in ctx.docs:
            name = f"{d.get('kind')}/{get(d, 'metadata', 'name', default='?')}"
            if d.get("kind") in ("Role", "ClusterRole"):
                for rule in d.get("rules", []) or []:
                    for field in ("verbs", "resources", "apiGroups"):
                        if "*" in (rule.get(field) or []):
                            yield f"{name}: wildcard in {field}"
                    if "secrets" in (rule.get("resources") or []) and \
                            not rule.get("resourceNames") and \
                            {"list", "watch"} & set(rule.get("verbs") or []):
                        yield f"{name}: list/watch on all secrets"
            if d.get("kind") in ("RoleBinding", "ClusterRoleBinding"):
                if get(d, "roleRef", "name") == "cluster-admin":
                    yield f"{name}: binds cluster-admin"
                for s in d.get("subjects", []) or []:
                    if s.get("name") in self.DANGEROUS_SUBJECTS:
                        yield f"{name}: grants to {s.get('name')}"


class X03DefaultDeny(BundleRule):
    id, chapter = "X03", 5

    def check(self, ctx):
        namespaces = {get(d, "metadata", "namespace") for d in ctx.docs
                      if d.get("kind") in WORKLOAD_KINDS}
        for ns in sorted(n for n in namespaces if n):
            covered = set()
            for p in ctx.docs:
                if p.get("kind") == "NetworkPolicy" and \
                        get(p, "metadata", "namespace") == ns and \
                        get(p, "spec", "podSelector") in ({}, None) and \
                        not get(p, "spec", "ingress") and \
                        not get(p, "spec", "egress"):
                    covered |= set(get(p, "spec", "policyTypes",
                                       default=["Ingress"]))
            for direction in ("Ingress", "Egress"):
                if direction not in covered:
                    yield f"namespace '{ns}' has no default-deny {direction}"


class X04DigestPinned(ContainerRule):
    id, chapter = "X04", 2

    def check_container(self, ctx, c, sc):
        if not parse_image(c.get("image", ""))[2]:
            yield (f"image '{c.get('image')}' is pinned by tag, not by "
                   f"digest (tags are mutable)")


BASELINE = (R01HostNetwork(), R02HostPIDIPC(), R03HostPath(),
            R04TokenAutomount(), R05DedicatedSA(), R06ImagePinned(),
            R07Privileged(), R08RunAsNonRoot(), R09NoEscalation(),
            R10DropAll(), R11ReadOnlyRoot(), R12Seccomp(), R13Resources(),
            R14Readiness(), R15Liveness())
EXTENDED = BASELINE + (X01SecretInEnv(), X02RBACWildcards(), X03DefaultDeny())
STRICT = EXTENDED + (X04DigestPinned(),)
PROFILES = {"baseline": BASELINE, "extended": EXTENDED, "strict": STRICT}


def audit_workload(doc, rules=BASELINE):
    """Returns a list of (rule_id, message) violations for one workload.
    Pod-level rules first, then each container's rules, in rule order."""
    ctx = Context(doc)
    violations = []
    for rule in rules:
        if isinstance(rule, PodRule):
            violations += [(rule.id, m) for m in rule.check(ctx)]
    for c in ctx.containers:
        single = Context(doc)
        single.containers = [c]
        for rule in rules:
            if isinstance(rule, ContainerRule):
                violations += [(rule.id, m) for m in rule.check(single)]
    return violations


def audit_bundle(docs, rules):
    """Cross-object findings: (rule_id, message) for every BundleRule."""
    ctx = Context({}, docs)
    return [(r.id, m) for r in rules if isinstance(r, BundleRule)
            for m in r.check(ctx)]


def load_documents(filename):
    with open(filename) as f:
        if yaml is not None:
            return [d for d in yaml.safe_load_all(f) if d]
        return [d for d in miniyaml.safe_load_all(f.read()) if d]


def expand(paths):
    files = []
    for path in paths:
        if os.path.isdir(path):
            files.extend(sorted(glob.glob(os.path.join(path, "*.yaml"))))
        else:
            files.append(path)
    return files


def main(paths, rules=BASELINE):
    total_workloads = 0
    total_violations = 0
    all_docs = []

    for filename in expand(paths):
        docs = load_documents(filename)
        all_docs.extend(docs)
        for doc in docs:
            if doc.get("kind") not in WORKLOAD_KINDS:
                continue
            total_workloads += 1
            name = f"{doc['kind']}/{get(doc, 'metadata', 'name', default='?')}"
            violations = audit_workload(doc, rules)
            if violations:
                print(f"FAIL  {name}  ({filename}): "
                      f"{len(violations)} violation(s)")
                for rule, message in violations:
                    print(f"      {rule}  {message}")
                total_violations += len(violations)
            else:
                print(f"PASS  {name}  ({filename})")

    if any(isinstance(r, BundleRule) for r in rules):
        cross = audit_bundle(all_docs, rules)
        print(f"{'FAIL' if cross else 'PASS'}  cross-object policy: "
              f"{len(cross)} violation(s)")
        for rule, message in cross:
            print(f"      {rule}  {message}")
        total_violations += len(cross)

    print(f"\naudited {total_workloads} workload(s): "
          f"{total_violations} violation(s)")
    return 1 if total_violations else 0


if __name__ == "__main__":
    args = sys.argv[1:]
    profile = "baseline"
    if args[:1] == ["--profile"] and len(args) >= 2:
        profile, args = args[1], args[2:]
        if profile not in PROFILES:
            sys.exit(f"unknown profile '{profile}' "
                     f"(choose from {', '.join(PROFILES)})")
    sys.exit(main(args or ["manifests"], PROFILES[profile]))
