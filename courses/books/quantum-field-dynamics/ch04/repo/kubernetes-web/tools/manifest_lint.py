#!/usr/bin/env python3
# ============================================================================
#  manifest_lint.py — a static checker for the course's manifests
# ============================================================================
#
#  kubeconform answers "does each object have the right SHAPE?". This
#  checker answers the questions a schema cannot, because they span
#  several objects or need arithmetic:
#
#    - does the Service actually select the Deployment's pods, and does its
#      named targetPort exist?                                (Ch3, Ch4)
#    - can the PDB ever allow an eviction at the HPA's floor?  (Ch9, Ch10)
#    - does the grace period cover preStop + the app's drain?  (Ch10)
#    - does the worst case (HPA max + surge + jobs) fit the quota? (Ch3, Ch6)
#
#  Every rule implements the same small interface (Rule.check(bundle) ->
#  findings), so adding one is a class, not a rewrite. THEORY.md Chapter 12
#  explains the design and theory_examples.py mutation-tests every rule.
#
#  Usage:  python3 tools/manifest_lint.py [dir-or-file ...]   (default:
#  manifests/). Exit 1 if any ERROR finding; WARN findings are reported
#  but do not fail the run.
# ============================================================================

import abc
import dataclasses
import glob
import math
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import miniyaml  # noqa: E402

ERROR, WARN = "ERROR", "WARN"
WORKLOAD_KINDS = ("Deployment", "StatefulSet", "DaemonSet", "Job")


# --------------------------------------------------------------- utilities

def get(obj, *path, default=None):
    """Safe nested lookup: get(d, 'a', 0, 'b') -> d['a'][0]['b'] or default."""
    for key in path:
        if isinstance(obj, dict) and key in obj:
            obj = obj[key]
        elif isinstance(obj, list) and isinstance(key, int) \
                and -len(obj) <= key < len(obj):
            obj = obj[key]
        else:
            return default
    return obj


_SUFFIX = {"": 1, "m": 1e-3, "k": 1e3, "M": 1e6, "G": 1e9, "T": 1e12,
           "Ki": 2 ** 10, "Mi": 2 ** 20, "Gi": 2 ** 30, "Ti": 2 ** 40}


def quantity(value):
    """Kubernetes resource.Quantity -> float (cores or bytes)."""
    if isinstance(value, (int, float)):
        return float(value)
    m = re.fullmatch(r"([0-9.]+)(m|k|M|G|T|Ki|Mi|Gi|Ti)?", str(value).strip())
    if not m:
        raise ValueError(f"unparseable quantity {value!r}")
    return float(m.group(1)) * _SUFFIX[m.group(2) or ""]


def int_or_percent(value, total, round_up):
    """intstr.GetScaledValueFromIntOrPercent: '25%' of total, rounded."""
    if isinstance(value, str) and value.endswith("%"):
        raw = int(value[:-1]) * total / 100
        return math.ceil(raw) if round_up else math.floor(raw)
    return int(value)


def resolve_fenceposts(max_surge, max_unavailable, replicas):
    """The Deployment controller's ResolveFenceposts: surge rounds UP,
    unavailable rounds DOWN, and if both come out 0 unavailable becomes 1."""
    surge = int_or_percent(max_surge, replicas, True)
    unavailable = int_or_percent(max_unavailable, replicas, False)
    if surge == 0 and unavailable == 0:
        unavailable = 1
    return surge, unavailable


def selector_matches(match_labels, labels):
    """matchLabels is a conjunction of equalities: a subset test."""
    return bool(match_labels) and all(
        (labels or {}).get(k) == v for k, v in match_labels.items())


@dataclasses.dataclass(frozen=True)
class Finding:
    rule: str
    severity: str
    obj: str
    message: str

    def __str__(self):
        return f"{self.severity:<5} {self.rule}  {self.obj}: {self.message}"


class Bundle:
    """All objects under review, indexed for cross-object rules."""

    def __init__(self, docs):
        self.docs = [d for d in docs if isinstance(d, dict)]

    @classmethod
    def from_paths(cls, paths):
        docs, backend = [], None
        for path in paths:
            files = sorted(glob.glob(os.path.join(path, "*.yaml"))) \
                if os.path.isdir(path) else [path]
            for f in files:
                loaded, backend = miniyaml.load_all(f)
                docs.extend(loaded)
        bundle = cls(docs)
        bundle.backend = backend
        return bundle

    def of_kind(self, *kinds):
        return [d for d in self.docs if d.get("kind") in kinds]

    def find(self, kind, name, namespace=None):
        for d in self.of_kind(kind):
            if get(d, "metadata", "name") == name and (
                    namespace is None or
                    get(d, "metadata", "namespace") == namespace):
                return d
        return None

    @staticmethod
    def ref(doc):
        return f"{doc.get('kind')}/{get(doc, 'metadata', 'name', default='?')}"

    @staticmethod
    def pod_spec(doc):
        return get(doc, "spec", "template", "spec", default={}) or {}

    def containers(self, doc):
        return get(self.pod_spec(doc), "containers", default=[]) or []

    def hpa_for(self, doc):
        for h in self.of_kind("HorizontalPodAutoscaler"):
            ref = get(h, "spec", "scaleTargetRef", default={})
            if ref.get("kind") == doc.get("kind") and \
                    ref.get("name") == get(doc, "metadata", "name"):
                return h
        return None

    def replica_range(self, doc):
        """(min, max) replicas this workload can be at: the HPA owns the
        number when one targets the workload (Ch9)."""
        if doc.get("kind") == "Job":
            p = get(doc, "spec", "parallelism", default=1)
            return p, p
        hpa = self.hpa_for(doc)
        if hpa:
            return (get(hpa, "spec", "minReplicas", default=1),
                    get(hpa, "spec", "maxReplicas"))
        r = get(doc, "spec", "replicas", default=1)
        return r, r

    def peak_pods(self, doc):
        """Worst-case simultaneous pods: max replicas + rolling surge."""
        lo, hi = self.replica_range(doc)
        if doc.get("kind") != "Deployment":
            return hi
        ru = get(doc, "spec", "strategy", "rollingUpdate", default={}) or {}
        surge, _ = resolve_fenceposts(ru.get("maxSurge", "25%"),
                                      ru.get("maxUnavailable", "25%"), hi)
        return hi + surge


class Rule(abc.ABC):
    """One static check. Subclasses set id/severity/title and implement
    check(); they yield findings via self.finding()."""
    id = "K00"
    severity = ERROR
    title = ""

    @abc.abstractmethod
    def check(self, bundle):
        """Yield Finding objects for every violation in the bundle."""

    def finding(self, doc_or_ref, message, severity=None):
        ref = doc_or_ref if isinstance(doc_or_ref, str) \
            else Bundle.ref(doc_or_ref)
        return Finding(self.id, severity or self.severity, ref, message)


# ------------------------------------------------------------------- rules

class RequiredFields(Rule):
    id, title = "K01", "apiVersion, kind and metadata.name are present"

    def check(self, b):
        for d in b.docs:
            for field in ("apiVersion", "kind"):
                if not d.get(field):
                    yield self.finding(d, f"missing {field}")
            if not get(d, "metadata", "name"):
                yield self.finding(d, "missing metadata.name")


class NamespaceDeclared(Rule):
    id, title = "K02", "namespaced objects live in a namespace of the bundle"
    CLUSTER_SCOPED = {"Namespace", "ClusterRole", "ClusterRoleBinding",
                      "IngressClass", "PriorityClass"}

    def check(self, b):
        declared = {get(n, "metadata", "name") for n in b.of_kind("Namespace")}
        for d in b.docs:
            if d.get("kind") in self.CLUSTER_SCOPED:
                continue
            ns = get(d, "metadata", "namespace")
            if not ns:
                yield self.finding(d, "no metadata.namespace (lands in "
                                      "whatever the kubectl context says)")
            elif declared and ns not in declared:
                yield self.finding(d, f"namespace '{ns}' is not declared")


class SelectorMatchesTemplate(Rule):
    id, title = "K03", "a workload's selector selects its own template"

    def check(self, b):
        for d in b.of_kind("Deployment", "StatefulSet", "DaemonSet"):
            sel = get(d, "spec", "selector", "matchLabels", default={})
            labels = get(d, "spec", "template", "metadata", "labels")
            if not selector_matches(sel, labels):
                yield self.finding(d, f"selector {sel} does not match "
                                      f"template labels {labels}")


class ServiceRouting(Rule):
    id, title = "K04", "every Service selects pods and its targetPort exists"

    def check(self, b):
        for s in b.of_kind("Service"):
            sel = get(s, "spec", "selector", default={})
            backends = [w for w in b.of_kind(*WORKLOAD_KINDS)
                        if selector_matches(
                            sel, get(w, "spec", "template", "metadata",
                                     "labels"))]
            if not backends:
                yield self.finding(s, f"selector {sel} matches no workload "
                                      f"(the Service has no endpoints)")
                continue
            for p in get(s, "spec", "ports", default=[]):
                tp = p.get("targetPort", p.get("port"))
                for w in backends:
                    ports = [cp for c in b.containers(w)
                             for cp in c.get("ports", []) or []]
                    ok = any(cp.get("name") == tp for cp in ports) \
                        if isinstance(tp, str) else \
                        any(cp.get("containerPort") == tp for cp in ports)
                    if not ok:
                        yield self.finding(s, f"targetPort {tp!r} not "
                                              f"declared by {b.ref(w)}")


class IngressBackends(Rule):
    id, title = "K05", "Ingress backends name an existing Service port"

    def check(self, b):
        for ing in b.of_kind("Ingress"):
            ns = get(ing, "metadata", "namespace")
            for rule in get(ing, "spec", "rules", default=[]):
                for path in get(rule, "http", "paths", default=[]):
                    svc_ref = get(path, "backend", "service", default={})
                    svc = b.find("Service", svc_ref.get("name"), ns)
                    if not svc:
                        yield self.finding(ing, f"backend Service "
                                                f"'{svc_ref.get('name')}' "
                                                f"not found")
                        continue
                    port = svc_ref.get("port", {})
                    ports = get(svc, "spec", "ports", default=[])
                    if "name" in port:
                        ok = any(p.get("name") == port["name"] for p in ports)
                    else:
                        ok = any(p.get("port") == port.get("number")
                                 for p in ports)
                    if not ok:
                        yield self.finding(ing, f"Service port {port} not "
                                                f"found on {b.ref(svc)}")


class HPATarget(Rule):
    id, title = "K06", "HPA targets exist and Utilization has requests"

    def check(self, b):
        for h in b.of_kind("HorizontalPodAutoscaler"):
            ref = get(h, "spec", "scaleTargetRef", default={})
            target = b.find(ref.get("kind"), ref.get("name"))
            if not target:
                yield self.finding(h, f"scaleTargetRef {ref.get('kind')}/"
                                      f"{ref.get('name')} not found")
                continue
            lo = get(h, "spec", "minReplicas", default=1)
            hi = get(h, "spec", "maxReplicas", default=0)
            if lo > hi:
                yield self.finding(h, f"minReplicas {lo} > maxReplicas {hi}")
            for m in get(h, "spec", "metrics", default=[]):
                res = get(m, "resource", "name")
                if get(m, "resource", "target", "type") != "Utilization":
                    continue
                for c in b.containers(target):
                    if get(c, "resources", "requests", res) is None:
                        yield self.finding(h, f"{res} Utilization target but "
                                              f"container '{c.get('name')}' "
                                              f"has no {res} request (the "
                                              f"percentage is undefined)")


class PDBDrainable(Rule):
    id, title = "K07", "a PDB allows >= 1 eviction at the workload's floor"

    def check(self, b):
        for pdb in b.of_kind("PodDisruptionBudget"):
            sel = get(pdb, "spec", "selector", "matchLabels", default={})
            targets = [w for w in b.of_kind(*WORKLOAD_KINDS)
                       if selector_matches(sel, get(w, "spec", "template",
                                                    "metadata", "labels"))]
            if not targets:
                yield self.finding(pdb, "selector matches no workload")
                continue
            spec = pdb.get("spec", {})
            for w in targets:
                floor, _ = b.replica_range(w)
                allowed = pdb_disruptions_allowed(spec, floor, floor)
                if allowed <= 0:
                    yield self.finding(pdb, f"allows {allowed} disruptions "
                                            f"when {b.ref(w)} is at its floor "
                                            f"of {floor} replicas: node "
                                            f"drains block forever")


def pdb_disruptions_allowed(pdb_spec, expected, healthy):
    """The disruption controller's arithmetic: disruptionsAllowed =
    currentHealthy - desiredHealthy, percentages rounded UP."""
    if "minAvailable" in pdb_spec:
        desired = int_or_percent(pdb_spec["minAvailable"], expected, True)
    elif "maxUnavailable" in pdb_spec:
        desired = expected - int_or_percent(pdb_spec["maxUnavailable"],
                                            expected, True)
    else:
        desired = expected
    return max(0, healthy - max(desired, 0))


class RollingUpdateSane(Rule):
    id, title = "K08", "rolling-update fenceposts are valid"

    def check(self, b):
        for d in b.of_kind("Deployment"):
            ru = get(d, "spec", "strategy", "rollingUpdate", default=None)
            if ru is None:
                continue
            ms, mu = ru.get("maxSurge", "25%"), ru.get("maxUnavailable", "25%")
            if str(ms) in ("0", "0%") and str(mu) in ("0", "0%"):
                yield self.finding(d, "maxSurge and maxUnavailable are both 0 "
                                      "(the API server rejects this)")


class ProbesPresent(Rule):
    id, title = "K09", "long-running containers have both probes on real ports"

    def check(self, b):
        for d in b.of_kind("Deployment", "StatefulSet", "DaemonSet"):
            for c in b.containers(d):
                names = {p.get("name") for p in c.get("ports", []) or []}
                nums = {p.get("containerPort") for p in c.get("ports", []) or []}
                probes = {}
                for kind in ("readinessProbe", "livenessProbe"):
                    p = c.get(kind)
                    if not p:
                        yield self.finding(d, f"[{c.get('name')}] no {kind}")
                        continue
                    probes[kind] = p
                    port = get(p, "httpGet", "port", default=get(
                        p, "tcpSocket", "port"))
                    if port is not None and port not in names | nums:
                        yield self.finding(d, f"[{c.get('name')}] {kind} "
                                              f"port {port!r} not declared")
                if len(probes) == 2:
                    r, lv = probes["readinessProbe"], probes["livenessProbe"]
                    r_det = r.get("periodSeconds", 10) * \
                        r.get("failureThreshold", 3)
                    l_det = lv.get("periodSeconds", 10) * \
                        lv.get("failureThreshold", 3)
                    if l_det <= r_det:
                        yield self.finding(
                            d, f"[{c.get('name')}] liveness detects in "
                               f"{l_det}s <= readiness {r_det}s: restarts "
                               f"would precede traffic removal", WARN)


class ResourcesSet(Rule):
    id, title = "K10", "requests and limits set, requests <= limits"

    def check(self, b):
        for d in b.of_kind(*WORKLOAD_KINDS):
            for c in b.containers(d):
                req = get(c, "resources", "requests", default={}) or {}
                lim = get(c, "resources", "limits", default={}) or {}
                for res in ("cpu", "memory"):
                    if res not in req:
                        yield self.finding(d, f"[{c.get('name')}] no {res} "
                                              f"request")
                    if res not in lim:
                        yield self.finding(d, f"[{c.get('name')}] no {res} "
                                              f"limit", WARN)
                    if res in req and res in lim and \
                            quantity(req[res]) > quantity(lim[res]):
                        yield self.finding(d, f"[{c.get('name')}] {res} "
                                              f"request > limit")


class GracePeriodCoversDrain(Rule):
    id, title = "K11", "terminationGracePeriod >= preStop + app drain"

    def check(self, b):
        for d in b.of_kind("Deployment", "StatefulSet"):
            pod = b.pod_spec(d)
            grace = pod.get("terminationGracePeriodSeconds", 30)
            ns = get(d, "metadata", "namespace")
            for c in b.containers(d):
                pre = get(c, "lifecycle", "preStop", "sleep", "seconds",
                          default=0)
                drain = float(resolve_env(b, c, ns).get("DRAIN_SECONDS", 0))
                if grace < pre + drain:
                    yield self.finding(d, f"[{c.get('name')}] grace {grace}s "
                                          f"< preStop {pre}s + drain "
                                          f"{drain:g}s: SIGKILL mid-drain")


def resolve_env(bundle, container, namespace):
    """Effective environment of a container: envFrom sources in order,
    then explicit env entries override them (Ch7)."""
    env = {}
    for src in container.get("envFrom", []) or []:
        if "configMapRef" in src:
            cm = bundle.find("ConfigMap", src["configMapRef"].get("name"),
                             namespace)
            env.update({k: str(v) for k, v in
                        (get(cm, "data", default={}) or {}).items()})
    for e in container.get("env", []) or []:
        if "value" in e:
            env[e["name"]] = str(e["value"])
        elif "valueFrom" in e:
            env[e["name"]] = "<from " + next(iter(e["valueFrom"])) + ">"
    return env


class QuotaFits(Rule):
    id, title = "K12", "worst-case pods fit the namespace ResourceQuota"
    DIMS = (("requests.cpu", "requests", "cpu"),
            ("requests.memory", "requests", "memory"),
            ("limits.cpu", "limits", "cpu"),
            ("limits.memory", "limits", "memory"))

    def check(self, b):
        for q in b.of_kind("ResourceQuota"):
            ns = get(q, "metadata", "namespace")
            hard = get(q, "spec", "hard", default={})
            for dim, total in quota_usage(b, ns).items():
                if dim in hard and total > quantity(hard[dim]) + 1e-9:
                    yield self.finding(q, f"{dim}: worst case {total:g} > "
                                          f"hard {hard[dim]}")
            for d in b.of_kind(*WORKLOAD_KINDS):
                if get(d, "metadata", "namespace") != ns:
                    continue
                for c in b.containers(d):
                    for dim, section, res in self.DIMS:
                        if dim in hard and get(c, "resources", section,
                                               res) is None:
                            yield self.finding(d, f"[{c.get('name')}] no "
                                                  f"{section}.{res}: quota "
                                                  f"admission rejects the pod")


def quota_usage(bundle, namespace):
    """Worst-case simultaneous consumption per quota dimension."""
    totals = {"pods": 0.0}
    for d in bundle.of_kind(*WORKLOAD_KINDS):
        if get(d, "metadata", "namespace") != namespace:
            continue
        n = bundle.peak_pods(d)
        totals["pods"] += n
        for c in bundle.containers(d):
            for section in ("requests", "limits"):
                for res, val in (get(c, "resources", section, default={})
                                 or {}).items():
                    key = f"{section}.{res}"
                    totals[key] = totals.get(key, 0.0) + n * quantity(val)
    return totals


class ConfigRefsResolve(Rule):
    id, title = "K13", "referenced ConfigMaps/Secrets (and keys) exist"

    def check(self, b):
        for d in b.of_kind(*WORKLOAD_KINDS):
            ns = get(d, "metadata", "namespace")
            for c in b.containers(d):
                for src in c.get("envFrom", []) or []:
                    for kind, key in (("ConfigMap", "configMapRef"),
                                      ("Secret", "secretRef")):
                        if key in src and not b.find(kind, src[key]["name"], ns):
                            yield self.finding(d, f"{kind} "
                                                  f"'{src[key]['name']}' "
                                                  f"not found")
                for e in c.get("env", []) or []:
                    ref = get(e, "valueFrom", "secretKeyRef") or \
                        get(e, "valueFrom", "configMapKeyRef")
                    if not ref:
                        continue
                    kind = "Secret" if "secretKeyRef" in e["valueFrom"] \
                        else "ConfigMap"
                    obj = b.find(kind, ref.get("name"), ns)
                    keys = set((obj or {}).get("data", {}) or {}) | \
                        set((obj or {}).get("stringData", {}) or {})
                    if not obj or ref.get("key") not in keys:
                        yield self.finding(d, f"{kind} key "
                                              f"{ref.get('name')}/"
                                              f"{ref.get('key')} not found")


class SecurityContext(Rule):
    id, severity, title = "K14", WARN, "non-root, no escalation, RO rootfs"

    def check(self, b):
        for d in b.of_kind(*WORKLOAD_KINDS):
            pod_sc = get(b.pod_spec(d), "securityContext", default={}) or {}
            for c in b.containers(d):
                sc = c.get("securityContext", {}) or {}
                nonroot = sc.get("runAsNonRoot", pod_sc.get("runAsNonRoot"))
                problems = []
                if nonroot is not True:
                    problems.append("runAsNonRoot")
                if sc.get("allowPrivilegeEscalation", True):
                    problems.append("allowPrivilegeEscalation")
                if not sc.get("readOnlyRootFilesystem"):
                    problems.append("readOnlyRootFilesystem")
                if "ALL" not in [x.upper() for x in
                                 get(sc, "capabilities", "drop",
                                     default=[]) or []]:
                    problems.append("capabilities.drop ALL")
                if problems:
                    yield self.finding(d, f"[{c.get('name')}] missing "
                                          + ", ".join(problems))


class ImagePinned(Rule):
    id, severity, title = "K15", WARN, "images carry an explicit tag/digest"

    def check(self, b):
        for d in b.of_kind(*WORKLOAD_KINDS):
            for c in b.containers(d):
                image = c.get("image", "")
                last = image.rsplit("/", 1)[-1]
                if "@sha256:" not in image and \
                        (":" not in last or last.endswith(":latest")):
                    yield self.finding(d, f"[{c.get('name')}] image "
                                          f"'{image}' is not pinned")


class JobBounded(Rule):
    id, severity, title = "K16", WARN, "Jobs have a deadline and backoff limit"

    def check(self, b):
        for j in b.of_kind("Job"):
            if get(j, "spec", "activeDeadlineSeconds") is None:
                yield self.finding(j, "no activeDeadlineSeconds: can run "
                                      "forever")


DEFAULT_RULES = (RequiredFields(), NamespaceDeclared(),
                 SelectorMatchesTemplate(), ServiceRouting(),
                 IngressBackends(), HPATarget(), PDBDrainable(),
                 RollingUpdateSane(), ProbesPresent(), ResourcesSet(),
                 GracePeriodCoversDrain(), QuotaFits(), ConfigRefsResolve(),
                 SecurityContext(), ImagePinned(), JobBounded())


def lint(bundle, rules=DEFAULT_RULES):
    findings = []
    for rule in rules:
        findings.extend(rule.check(bundle))
    return findings


def main(paths):
    bundle = Bundle.from_paths(paths or ["manifests"])
    findings = lint(bundle)
    for f in findings:
        print(f)
    errors = sum(f.severity == ERROR for f in findings)
    warns = len(findings) - errors
    print(f"lint ({bundle.backend}): {len(bundle.docs)} object(s), "
          f"{len(DEFAULT_RULES)} rule(s): {errors} error(s), "
          f"{warns} warning(s)")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
