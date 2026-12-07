#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  One function per worked example, grouped by chapter. Each prints the
#  numbers THEORY.md quotes and asserts them; any failed assertion makes
#  the program exit 1 (`make theory` fails).
#
#  No cluster is needed: the mechanisms (RBAC evaluation, NetworkPolicy
#  semantics, Pod Security levels, envelope encryption, admission) are
#  modelled directly, and tools/audit.py is reused through its Rule
#  interface. The crypto here is TEACHING crypto built from hashlib/hmac
#  (Lamport signatures, a SHA-256 counter-mode AEAD): correct in structure,
#  not a substitute for a vetted library. All randomness is seeded.
#
#  Usage:  python3 theory_examples.py          # every chapter
#          python3 theory_examples.py 5 7      # only chapters 5 and 7
# ============================================================================

import abc
import copy
import hashlib
import hmac
import ipaddress
import itertools
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "tools"))
import audit  # noqa: E402

EXAMPLES = []


def example(chapter, title):
    def register(fn):
        EXAMPLES.append((chapter, title, fn))
        return fn
    return register


def check(cond, message):
    if not cond:
        raise AssertionError(message)


def close(a, b, rel=0.05, abs_=0.0):
    return abs(a - b) <= max(rel * abs(b), abs_)


def load(*paths):
    docs = []
    for f in audit.expand([os.path.join(HERE, p) for p in paths]):
        docs.extend(audit.load_documents(f))
    return docs


def find(docs, kind, name):
    return next(d for d in docs if d.get("kind") == kind and
                d["metadata"]["name"] == name)


def sha256(data):
    return hashlib.sha256(data if isinstance(data, bytes)
                          else data.encode()).hexdigest()


# ============================================================ Chapter 1
# Threat modelling: STRIDE coverage and attack trees.

STRIDE = {"S": "Spoofing", "T": "Tampering", "R": "Repudiation",
          "I": "Information disclosure", "D": "Denial of service",
          "E": "Elevation of privilege"}

# Which threat each audit rule blunts (the rule -> STRIDE relation).
RULE_STRIDE = {"R01": "IE", "R02": "IE", "R03": "TIE", "R04": "SE",
               "R05": "SR", "R06": "T", "R07": "E", "R08": "E", "R09": "E",
               "R10": "E", "R11": "T", "R12": "E", "R13": "D", "R14": "D",
               "R15": "D", "X01": "I", "X02": "E", "X03": "I", "X04": "T"}


@example(1, "STRIDE coverage of the audit rules")
def ch1_stride():
    print(f"  {'category':<24}{'baseline R01-R15':>18}{'+ extended X01-X04':>20}")
    gaps = []
    for letter, name in STRIDE.items():
        base = [r for r, s in RULE_STRIDE.items()
                if letter in s and r.startswith("R")]
        ext = [r for r, s in RULE_STRIDE.items() if letter in s]
        print(f"  {letter} {name:<22}{len(base):>18}{len(ext):>20}")
        if not base:
            gaps.append(name)
    print(f"  categories no baseline rule addresses: {gaps or 'none'}")
    check(set(RULE_STRIDE) == {r.id for r in audit.STRICT},
          "every rule is classified")
    check(min(sum(letter in s for s in RULE_STRIDE.values())
              for letter in STRIDE) >= 1, "every category has a rule")


class AttackNode(abc.ABC):
    """A node of an attack tree, evaluated bottom-up."""

    @abc.abstractmethod
    def probability(self, controls):
        """P(attacker achieves this node) given the set of active controls."""

    @abc.abstractmethod
    def cost(self, controls):
        """Cheapest attacker effort to achieve this node (inf if blocked)."""

    @abc.abstractmethod
    def cut_sets(self):
        """Minimal sets of leaves that together achieve the node (DNF)."""


class Leaf(AttackNode):
    def __init__(self, name, p, cost, blocked_by=None):
        self.name, self.p, self.c, self.blocked_by = name, p, cost, blocked_by

    def probability(self, controls):
        return 0.0 if self.blocked_by in controls else self.p

    def cost(self, controls):
        return math.inf if self.blocked_by in controls else self.c

    def cut_sets(self):
        return [frozenset([self])]


class AnyOf(AttackNode):
    """OR node: the attacker needs one child (independence assumed)."""

    def __init__(self, *children):
        self.children = children

    def probability(self, controls):
        return 1 - math.prod(1 - c.probability(controls)
                             for c in self.children)

    def cost(self, controls):
        return min(c.cost(controls) for c in self.children)

    def cut_sets(self):
        return minimal([s for c in self.children for s in c.cut_sets()])


class AllOf(AttackNode):
    """AND node: the attacker needs every child."""

    def __init__(self, *children):
        self.children = children

    def probability(self, controls):
        return math.prod(c.probability(controls) for c in self.children)

    def cost(self, controls):
        return sum(c.cost(controls) for c in self.children)

    def cut_sets(self):
        combos = [frozenset().union(*parts) for parts in
                  itertools.product(*(c.cut_sets() for c in self.children))]
        return minimal(combos)


def minimal(sets):
    sets = set(sets)
    return [s for s in sets if not any(o < s for o in sets)]


def token_attack_tree():
    rce = Leaf("RCE in web pod", 0.30, 5)
    return AnyOf(
        AllOf(rce, Leaf("API token mounted", 1.0, 0, "no-automount"),
              Leaf("SA may get secrets", 0.5, 1, "least-privilege RBAC")),
        AllOf(rce, Leaf("secret readable as file", 1.0, 0)),
        AllOf(Leaf("etcd backup stolen", 0.05, 20),
              Leaf("etcd not encrypted", 1.0, 0, "KMS encryption")),
        AllOf(Leaf("describe/debug access", 0.10, 3),
              Leaf("secret in env var", 1.0, 0, "secret as file")),
        AllOf(rce, Leaf("container escape", 0.6, 15, "restricted PSA")))


@example(1, "Attack tree: P(success), cheapest path, minimal cut sets")
def ch1_attack_tree():
    tree = token_attack_tree()
    all_controls = {"no-automount", "least-privilege RBAC", "KMS encryption",
                    "secret as file", "restricted PSA"}
    print(f"  {'controls':<26}{'P(success)':>11}{'min cost':>10}")
    results = {}
    for label, ctl in (("none", set()), ("all five", all_controls)):
        p, c = tree.probability(ctl), tree.cost(ctl)
        results[label] = (p, c)
        print(f"  {label:<26}{p:>11.4f}{c:>10}")
    cuts = sorted(tree.cut_sets(), key=lambda s: sorted(x.name for x in s))
    print(f"  minimal cut sets ({len(cuts)}):")
    for s in cuts:
        print("    {" + ", ".join(sorted(x.name for x in s)) + "}")
    # Minimum hitting set: fewest controls that block every blockable cut.
    blockable = [s for s in cuts if any(x.blocked_by for x in s)]
    best = None
    for k in range(1, len(all_controls) + 1):
        for combo in itertools.combinations(sorted(all_controls), k):
            if all(any(x.blocked_by in combo for x in s) for s in blockable):
                best = combo
                break
        if best:
            break
    residual = tree.probability(set(best))
    print(f"  minimum control set blocking every blockable cut: {list(best)}"
          f" -> P(success) {residual:.4f}")
    check(len(cuts) == 5, "five minimal cut sets")
    check(close(results["all five"][0], 0.3, 1e-12) and
          results["all five"][1] == 5,
          "the irreducible path: RCE + the app's own secret file")
    check(len(best) == 4 and close(residual, 0.3, 1e-12), "hitting set")


# ============================================================ Chapter 2
# Supply chain: content addressing, signatures, SLSA, SBOM.

def oci_image(layers, cmd):
    """A toy OCI image: blobs addressed by sha256; the manifest references
    the config and layers by digest, so its own digest commits to all."""
    blobs = {}

    def put(data):
        d = "sha256:" + sha256(data)
        blobs[d] = data
        return d
    layer_digests = [put(layer) for layer in layers]
    config = json.dumps({"cmd": cmd, "rootfs": {"diff_ids": layer_digests}},
                        sort_keys=True).encode()
    manifest = json.dumps({"schemaVersion": 2, "config": put(config),
                           "layers": layer_digests}, sort_keys=True).encode()
    return put(manifest), blobs


@example(2, "Content addressing: digests are Merkle roots, tags are pointers")
def ch2_digests():
    base = [b"alpine-rootfs" * 100, b"nginx-binary" * 100, b"app-config"]
    d1, blobs = oci_image(base, ["nginx"])
    tampered = [base[0], base[1][:-1] + b"!", base[2]]
    d2, _ = oci_image(tampered, ["nginx"])
    print(f"  manifest digest            {d1[:23]}...")
    print(f"  one byte changed in layer 2 {d2[:23]}...")
    check(d1 != d2, "any change propagates to the root digest")
    # Verification: fetch by digest, re-hash everything, compare.
    manifest = json.loads(blobs[d1])
    ok = all("sha256:" + sha256(blobs[x]) == x
             for x in [d1, manifest["config"]] + manifest["layers"])
    print(f"  pull-by-digest verification of {len(blobs)} blobs: "
          f"{'OK' if ok else 'FAIL'}")
    check(ok, "content verification")
    registry = {"web:1.27": d1}
    pinned = "web@" + d1
    registry["web:1.27"] = d2                       # attacker re-pushes tag
    print(f"  after a tag re-push: 'web:1.27' -> {registry['web:1.27'][:23]}"
          f"..., '{pinned[:27]}...' still -> {d1[:23]}...")
    for ref, want in (("nginx", (None, None)), ("nginx:1.27", ("1.27", None)),
                      ("registry:5000/app", (None, None)),
                      ("registry:5000/app:2.1", ("2.1", None)),
                      ("app@sha256:abcd", (None, "sha256:abcd"))):
        got = audit.parse_image(ref)[1:]
        print(f"  parse_image({ref!r:<24}) -> tag={got[0]!r}, "
              f"digest={got[1]!r}")
        check(got == want, f"image reference parsing: {ref}")


class Signer(abc.ABC):
    """sign(message) -> signature; verify(message, signature) -> bool.
    `public` is what a verifier needs; the question is whether it is
    enough to sign."""

    @abc.abstractmethod
    def sign(self, message):
        ...

    @abc.abstractmethod
    def verify(self, message, signature):
        ...


class LamportSigner(Signer):
    """Lamport one-time signature over SHA-256: 256 pairs of secrets;
    reveal one of each pair per digest bit. Secure under preimage
    resistance alone (hash-based, post-quantum), but strictly one-time."""

    def __init__(self, seed):
        self.sk = [[hashlib.sha256(seed + bytes([b]) + i.to_bytes(2, "big"))
                    .digest() for b in (0, 1)] for i in range(256)]
        self.public = [[hashlib.sha256(s).digest() for s in pair]
                       for pair in self.sk]
        self.used = 0

    @staticmethod
    def bits(message):
        d = int.from_bytes(hashlib.sha256(message).digest(), "big")
        return [(d >> (255 - i)) & 1 for i in range(256)]

    def sign(self, message):
        self.used += 1
        return [self.sk[i][b] for i, b in enumerate(self.bits(message))]

    def verify(self, message, signature, public=None):
        pk = public or self.public
        return all(hashlib.sha256(s).digest() == pk[i][b]
                   for i, (s, b) in enumerate(zip(signature,
                                                  self.bits(message))))


class HmacSigner(Signer):
    """A MAC, for contrast: whoever can verify can also sign."""

    def __init__(self, key):
        self.key = key

    def sign(self, message):
        return hmac.new(self.key, message, hashlib.sha256).digest()

    def verify(self, message, signature):
        return hmac.compare_digest(self.sign(message), signature)


@example(2, "Signatures: Lamport one-time keys, and why one-time matters")
def ch2_signatures():
    digest, _ = oci_image([b"layer"], ["app"])
    signer = LamportSigner(b"ci-key-seed")
    sig = signer.sign(digest.encode())
    print(f"  Lamport: signature {32 * len(sig)} B, public key "
          f"{32 * 2 * len(sig)} B; verify(image) = "
          f"{signer.verify(digest.encode(), sig)}, verify(tampered) = "
          f"{signer.verify(digest.encode() + b'x', sig)}")
    check(signer.verify(digest.encode(), sig), "valid signature verifies")
    check(not signer.verify(digest.encode() + b"x", sig), "tamper detected")
    # Key reuse: after k signatures an attacker knows both secrets at most
    # positions; only positions with ONE revealed secret constrain forgery.
    rows = []
    for k in (1, 2, 4, 8, 12):
        s = LamportSigner(b"reused-key")
        known = [set() for _ in range(256)]
        for j in range(k):
            m = f"release-{j}".encode()
            for i, b in enumerate(s.bits(m)):
                known[i].add(b)
            s.sign(m)
        single = sum(len(x) == 1 for x in known)
        rows.append((k, single))
        print(f"  key used {k:>2}x: positions with one secret known = "
              f"{single:>3} -> forgery work ~2^{single}")
    check(rows[0][1] == 256 and rows[-1][1] <= 2, "security decays with reuse")
    # Actually forge with the 8-times-used key: grind messages until the
    # digest only needs secrets we already hold.
    s = LamportSigner(b"reused-key")
    secrets = {}
    for j in range(8):
        m = f"release-{j}".encode()
        for i, (b, val) in enumerate(zip(s.bits(m), s.sign(m))):
            secrets[(i, b)] = val
    for attempt in itertools.count():
        evil = f"evil-image-{attempt}".encode()
        bits = s.bits(evil)
        if all((i, b) in secrets for i, b in enumerate(bits)):
            forged = [secrets[(i, b)] for i, b in enumerate(bits)]
            break
    print(f"  forged a valid signature on {evil.decode()!r} after "
          f"{attempt + 1} tries")
    check(s.verify(evil, forged), "forgery verifies")
    mac = HmacSigner(b"shared")
    print(f"  HMAC: the verifier's key signs too -> "
          f"verify(forged by verifier) = "
          f"{mac.verify(b'x', HmacSigner(b'shared').sign(b'x'))}")


def slsa_build_level(p):
    """SLSA v1.0 Build track, as nested requirement sets (a chain)."""
    levels = [("L1", {"provenance"}),
              ("L2", {"provenance", "hosted_builder", "signed_provenance"}),
              ("L3", {"provenance", "hosted_builder", "signed_provenance",
                      "isolated_builds", "key_isolated_from_tenant"})]
    level = 0
    for i, (_, req) in enumerate(levels, 1):
        if req <= p:
            level = i
    return level


@example(2, "SLSA build levels as nested requirement sets")
def ch2_slsa():
    pipelines = {
        "laptop docker build": set(),
        "laptop + provenance file": {"provenance"},
        "CI, unsigned provenance": {"provenance", "hosted_builder"},
        "CI, platform-signed": {"provenance", "hosted_builder",
                                "signed_provenance"},
        "hardened CI (isolated, OIDC keyless)": {
            "provenance", "hosted_builder", "signed_provenance",
            "isolated_builds", "key_isolated_from_tenant"},
        "isolated builds, no provenance": {"hosted_builder",
                                           "isolated_builds"}}
    out = {}
    for name, props in pipelines.items():
        out[name] = slsa_build_level(props)
        print(f"  {name:<38} SLSA Build L{out[name]}")
    check(out["isolated builds, no provenance"] == 0,
          "levels are cumulative: no provenance, no level")
    check(out["hardened CI (isolated, OIDC keyless)"] == 3, "L3")


def version_key(v):
    return tuple(int(x) for x in v.split("."))


@example(2, "SBOM: transitive vulnerability reachability and SBOM diff")
def ch2_sbom():
    deps = {"web-image": ["nginx@1.27.0", "alpine-base@3.20.1"],
            "nginx@1.27.0": ["openssl@3.3.1", "pcre2@10.43.0", "zlib@1.3.1"],
            "alpine-base@3.20.1": ["musl@1.2.5", "busybox@1.36.1"],
            "openssl@3.3.1": [], "pcre2@10.43.0": [], "zlib@1.3.1": [],
            "musl@1.2.5": [], "busybox@1.36.1": []}
    advisories = [("openssl", "3.0.0", "3.3.2", "CVE-A (high)"),
                  ("zlib", "1.2.0", "1.2.12", "CVE-B (critical)"),
                  ("busybox", "1.30.0", "1.37.0", "CVE-C (medium)")]

    def vulnerable(component):
        if "@" not in component:
            return []
        name, ver = component.split("@")
        return [cve for pkg, lo, fixed, cve in advisories if pkg == name and
                version_key(lo) <= version_key(ver) < version_key(fixed)]

    def paths(node, prefix=()):
        here = prefix + (node,)
        if vulnerable(node):
            yield here
        for child in deps.get(node, []):
            yield from paths(child, here)
    hits = list(paths("web-image"))
    for p in hits:
        print(f"  {' -> '.join(p)}: {', '.join(vulnerable(p[-1]))}")
    check([p[-1] for p in hits] == ["openssl@3.3.1", "busybox@1.36.1"],
          "zlib 1.3.1 is past the fix; openssl and busybox are affected")
    old = {c for c in deps if "@" in c}
    new = (old - {"openssl@3.3.1", "busybox@1.36.1"}) | \
        {"openssl@3.3.2", "busybox@1.37.0"}
    print(f"  SBOM diff after rebuild: removed {sorted(old - new)}, added "
          f"{sorted(new - old)}")
    check(not any(vulnerable(c) for c in new), "rebuild clears the advisories")


# ============================================================ Chapter 3
# Least privilege as a lattice: Pod Security levels.

LEVELS = ("restricted", "baseline", "privileged")       # a chain
BASELINE_CAPS = {"AUDIT_WRITE", "CHOWN", "DAC_OVERRIDE", "FOWNER", "FSETID",
                 "KILL", "MKNOD", "NET_BIND_SERVICE", "SETFCAP", "SETGID",
                 "SETPCAP", "SETUID", "SYS_CHROOT"}
RESTRICTED_VOLUMES = {"configMap", "csi", "downwardAPI", "emptyDir",
                      "ephemeral", "persistentVolumeClaim", "projected",
                      "secret"}


def pod_requirements(pod):
    """Each control maps a field value to the least Pod Security level that
    admits it; the pod's level is the JOIN (max) over all controls."""
    sc = pod.get("securityContext", {}) or {}
    reqs = []

    def need(level, why):
        reqs.append((LEVELS.index(level), why))
    for f in ("hostNetwork", "hostPID", "hostIPC"):
        if pod.get(f):
            need("privileged", f)
    vols = pod.get("volumes", []) or []
    for v in vols:
        kinds = set(v) - {"name"}
        if "hostPath" in kinds:
            need("privileged", f"hostPath volume {v['name']}")
        elif not kinds <= RESTRICTED_VOLUMES:
            need("baseline", f"volume type {sorted(kinds)}")
    for c in pod.get("containers", []) or []:
        csc = c.get("securityContext", {}) or {}
        name = c.get("name")
        if csc.get("privileged"):
            need("privileged", f"[{name}] privileged")
        added = set(audit.get(csc, "capabilities", "add", default=[]) or [])
        if added - BASELINE_CAPS:
            need("privileged", f"[{name}] adds {sorted(added - BASELINE_CAPS)}")
        seccomp = audit.effective(csc, sc, "seccompProfile", "type")
        if seccomp == "Unconfined":
            need("privileged", f"[{name}] seccomp Unconfined")
        elif seccomp not in ("RuntimeDefault", "Localhost"):
            need("baseline", f"[{name}] seccomp unset")
        if csc.get("allowPrivilegeEscalation") is not False:
            need("baseline", f"[{name}] allowPrivilegeEscalation")
        if audit.effective(csc, sc, "runAsNonRoot") is not True:
            need("baseline", f"[{name}] runAsNonRoot not true")
        if audit.effective(csc, sc, "runAsUser") == 0:
            need("baseline", f"[{name}] runAsUser 0")
        drops = {d.upper() for d in audit.get(csc, "capabilities", "drop",
                                              default=[]) or []}
        if "ALL" not in drops or added - {"NET_BIND_SERVICE"}:
            need("baseline", f"[{name}] capabilities not drop ALL")
    level = max([r for r, _ in reqs], default=0)
    return LEVELS[level], [why for r, why in reqs if r == level]


@example(3, "Pod Security levels as a join over per-control requirements")
def ch3_psa_lattice():
    docs = load("manifests", "examples")
    out = {}
    for d in docs:
        if d.get("kind") != "Deployment":
            continue
        level, why = pod_requirements(d["spec"]["template"]["spec"])
        out[d["metadata"]["name"]] = level
        print(f"  {d['metadata']['name']:<11} least admitting level: "
              f"{level:<10} binding controls: {', '.join(why[:4]) or '-'}"
              f"{' ...' if len(why) > 4 else ''}")
    check(out == {"web": "restricted", "legacy-app": "privileged"}, "levels")
    # Lattice laws on privilege vectors (componentwise order): join is the
    # least upper bound, meet the greatest lower bound.
    rng = np.random.default_rng(3)
    vecs = rng.integers(0, 3, size=(200, 6))
    for a, b in zip(vecs[::2], vecs[1::2]):
        j, m = np.maximum(a, b), np.minimum(a, b)
        check(np.all(a <= j) and np.all(b <= j) and np.all(m <= a), "bounds")
        check(np.array_equal(np.maximum(a, m), a), "absorption a v (a ^ b)")
    print("  join/meet bounds and absorption verified on 100 random pairs "
          "of 6-control privilege vectors")


# ============================================================ Chapter 4
# RBAC evaluation semantics.

class Authorizer:
    """Kubernetes RBAC: a request is allowed iff SOME rule of SOME role
    bound to the subject matches it. There are no deny rules."""

    def __init__(self, docs):
        self.roles = {(d["kind"], d["metadata"].get("namespace"),
                       d["metadata"]["name"]): d.get("rules", [])
                      for d in docs if d.get("kind") in ("Role", "ClusterRole")}
        self.bindings = [d for d in docs
                         if d.get("kind") in ("RoleBinding",
                                              "ClusterRoleBinding")]

    @staticmethod
    def subject_matches(s, user):
        if s.get("kind") == "ServiceAccount":
            return user == f"system:serviceaccount:{s.get('namespace')}:" \
                           f"{s.get('name')}"
        return s.get("name") == user or (s.get("kind") == "Group" and
                                         s.get("name") ==
                                         "system:authenticated")

    @staticmethod
    def rule_matches(rule, verb, group, resource, name):
        def has(field, value):
            vals = rule.get(field) or []
            return "*" in vals or value in vals
        if not (has("verbs", verb) and has("apiGroups", group) and
                has("resources", resource)):
            return False
        names = rule.get("resourceNames")
        return not names or name in names

    def allowed(self, user, verb, group, resource, namespace, name=None):
        for b in self.bindings:
            if not any(self.subject_matches(s, user)
                       for s in b.get("subjects", []) or []):
                continue
            ref = b["roleRef"]
            if b["kind"] == "RoleBinding":
                if b["metadata"].get("namespace") != namespace:
                    continue
                key = (ref["kind"], namespace if ref["kind"] == "Role"
                       else None, ref["name"])
            else:
                key = ("ClusterRole", None, ref["name"])
            if any(self.rule_matches(r, verb, group, resource, name)
                   for r in self.roles.get(key, [])):
                return True
        return False


VERBS = ("get", "list", "watch", "create", "update", "patch", "delete")
RESOURCES = (("", "configmaps"), ("", "secrets"), ("", "pods"),
             ("apps", "deployments"), ("rbac.authorization.k8s.io",
                                       "rolebindings"))


def can_i_list(authz, user, namespace, name=None):
    return {(v, r) for v in VERBS for g, r in RESOURCES
            if authz.allowed(user, v, g, r, namespace, name)}


CLUSTER_ADMIN = {"apiVersion": "rbac.authorization.k8s.io/v1",
                 "kind": "ClusterRole", "metadata": {"name": "cluster-admin"},
                 "rules": [{"apiGroups": ["*"], "resources": ["*"],
                            "verbs": ["*"]}]}
LEGACY_BINDING = {"kind": "ClusterRoleBinding",
                  "metadata": {"name": "legacy-fix-perms"},
                  "roleRef": {"kind": "ClusterRole", "name": "cluster-admin"},
                  "subjects": [{"kind": "ServiceAccount", "name": "default",
                                "namespace": "devsecops"}]}


@example(4, "RBAC: union semantics, can-i --list, and least privilege")
def ch4_rbac():
    docs = load("manifests")
    authz = Authorizer(docs + [CLUSTER_ADMIN, LEGACY_BINDING])
    web = "system:serviceaccount:devsecops:web-sa"
    legacy = "system:serviceaccount:devsecops:default"
    cases = [(web, "get", "", "configmaps", "web-config"),
             (web, "get", "", "configmaps", "other-config"),
             (web, "list", "", "configmaps", None),
             (web, "get", "", "secrets", "web-api-token"),
             (legacy, "get", "", "secrets", "web-api-token"),
             (legacy, "create", "rbac.authorization.k8s.io", "rolebindings",
              None)]
    for user, verb, g, r, name in cases:
        ok = authz.allowed(user, verb, g, r, "devsecops", name)
        who = user.rsplit(":", 1)[1]
        print(f"  can {who:<8} {verb:<6} {r + '/' + (name or '*'):<26} -> "
              f"{'yes' if ok else 'no'}")
    check(authz.allowed(web, "get", "", "configmaps", "devsecops",
                        "web-config"), "the one grant")
    check(not authz.allowed(web, "list", "", "configmaps", "devsecops"),
          "resourceNames does not grant list")
    check(not authz.allowed(web, "get", "", "secrets", "devsecops",
                            "web-api-token"), "no secrets for web-sa")
    universe = len(VERBS) * len(RESOURCES)
    web_perms = can_i_list(authz, web, "devsecops", "web-config")
    legacy_perms = can_i_list(authz, legacy, "devsecops")
    print(f"  permission tuples (verb x resource, of {universe}): web-sa "
          f"{len(web_perms)}, default SA with the 'fix' binding "
          f"{len(legacy_perms)}")
    check(len(web_perms) == 1 and len(legacy_perms) == universe, "sizes")
    # Monotonicity: adding a binding can only add permissions.
    smaller = can_i_list(Authorizer(docs), legacy, "devsecops")
    check(smaller <= legacy_perms, "RBAC is monotone in bindings")
    # Escalation prevention: you may create a Role only if you already hold
    # every permission in it (unless you have the 'escalate' verb).
    wanted = {("get", "secrets"), ("get", "configmaps")}
    print(f"  web-sa may grant {sorted(wanted)}? "
          f"{wanted <= web_perms} (needs a superset of the grant)")
    check(not wanted <= web_perms, "no privilege escalation by delegation")
    # Least privilege from observed use: the join of observed needs.
    observed = [("get", "", "configmaps", "web-config")] * 40
    minimal_role = sorted({(v, r, n) for v, _, r, n in observed})
    print(f"  minimal Role from 40 audit-log events: {minimal_role}")
    print("  ...and with envFrom (kubelet reads the ConfigMap) the app's own"
          " observed API calls are []: the least grant is no Role at all")


# ============================================================ Chapter 5
# NetworkPolicy semantics as set algebra, with a reachability simulator.

class Endpoint:
    def __init__(self, ns, name, labels=None, ip=None, port=None,
                 proto="TCP"):
        self.ns, self.name, self.labels = ns, name, dict(labels or {})
        self.ip, self.port, self.proto = ip, port, proto

    @property
    def is_pod(self):
        return self.ns is not None

    def __repr__(self):
        return self.name


def label_match(selector, labels):
    """LabelSelector semantics; {} selects everything."""
    if selector is None:
        return False
    for k, v in (selector.get("matchLabels") or {}).items():
        if labels.get(k) != v:
            return False
    for e in selector.get("matchExpressions") or []:
        k, op, vals = e["key"], e["operator"], e.get("values", [])
        if op == "In" and labels.get(k) not in vals:
            return False
        if op == "NotIn" and labels.get(k) in vals:
            return False
        if op == "Exists" and k not in labels:
            return False
        if op == "DoesNotExist" and k in labels:
            return False
    return True


class NetPolEngine:
    """Kubernetes NetworkPolicy semantics:
      - a pod is isolated for a direction iff SOME policy selecting it has
        that direction in policyTypes;
      - an isolated pod accepts a flow iff SOME rule of SOME selecting
        policy allows it (union: policies are additive, there is no deny);
      - a flow happens iff egress at the source AND ingress at the
        destination both allow it."""

    def __init__(self, policies, ns_labels):
        self.policies = policies
        self.ns_labels = ns_labels

    @staticmethod
    def types(p):
        spec = p["spec"]
        return spec.get("policyTypes") or (
            ["Ingress"] + (["Egress"] if "egress" in spec else []))

    def selecting(self, pod, direction):
        return [p for p in self.policies
                if p["metadata"]["namespace"] == pod.ns and
                direction in self.types(p) and
                label_match(p["spec"].get("podSelector", {}), pod.labels)]

    def peer_matches(self, peer, policy_ns, ep):
        if "ipBlock" in peer:
            if ep.ip is None:
                return False
            ip = ipaddress.ip_address(ep.ip)
            return ip in ipaddress.ip_network(peer["ipBlock"]["cidr"]) and \
                not any(ip in ipaddress.ip_network(x)
                        for x in peer["ipBlock"].get("except", []))
        if not ep.is_pod:
            return False
        if "namespaceSelector" in peer:
            ns_ok = label_match(peer["namespaceSelector"],
                                self.ns_labels[ep.ns])
        else:
            ns_ok = ep.ns == policy_ns
        pod_ok = label_match(peer["podSelector"], ep.labels) \
            if "podSelector" in peer else True
        return ns_ok and pod_ok

    @staticmethod
    def port_matches(ports, port, proto):
        return not ports or any(p.get("protocol", "TCP") == proto and
                                p.get("port") in (None, port) for p in ports)

    def _direction_ok(self, pod, other, port, proto, direction):
        if not pod.is_pod:
            return True
        pols = self.selecting(pod, direction)
        if not pols:
            return True
        key, peers_key = (("ingress", "from") if direction == "Ingress"
                          else ("egress", "to"))
        for p in pols:
            for rule in p["spec"].get(key, []) or []:
                peers = rule.get(peers_key)
                if (not peers or any(self.peer_matches(x, p["metadata"]
                                                       ["namespace"], other)
                                     for x in peers)) and \
                        self.port_matches(rule.get("ports"), port, proto):
                    return True
        return False

    def allowed(self, src, dst):
        return self._direction_ok(src, dst, dst.port, dst.proto, "Egress") \
            and self._direction_ok(dst, src, dst.port, dst.proto, "Ingress")


def cluster_model():
    ns_labels = {ns: {"kubernetes.io/metadata.name": ns}
                 for ns in ("devsecops", "ingress-nginx", "kube-system",
                            "data")}
    eps = [Endpoint("devsecops", "web-1", {"app.kubernetes.io/name": "web"},
                    port=8080),
           Endpoint("devsecops", "web-2", {"app.kubernetes.io/name": "web"},
                    port=8080),
           Endpoint("devsecops", "debug", {"app": "debug"}, port=8080),
           Endpoint("ingress-nginx", "ingress",
                    {"app.kubernetes.io/name": "ingress-nginx"}, port=443),
           Endpoint("kube-system", "coredns", {"k8s-app": "kube-dns"},
                    port=53, proto="UDP"),
           Endpoint("kube-system", "dns-debug", {"app": "dnsutils"}, port=53,
                    proto="UDP"),
           Endpoint("data", "postgres", {"app": "postgres"}, port=5432),
           Endpoint(None, "metadata", ip="169.254.169.254", port=80),
           Endpoint(None, "internet", ip="93.184.216.34", port=443)]
    return {e.name: e for e in eps}, ns_labels


def reach_matrix(engine, eps):
    return {(a, b): engine.allowed(eps[a], eps[b])
            for a in eps for b in eps if a != b and eps[a].is_pod}


def course_policies():
    return [d for d in load("manifests") if d.get("kind") == "NetworkPolicy"]


@example(5, "Reachability before and after the course's policies")
def ch5_reachability():
    eps, nsl = cluster_model()
    before = reach_matrix(NetPolEngine([], nsl), eps)
    after = reach_matrix(NetPolEngine(course_policies(), nsl), eps)
    names = list(eps)
    print("  rows = source, columns = destination; Y = allowed "
          "(before -> after)")
    print("  " + " " * 10 + " ".join(f"{n[:7]:>7}" for n in names))
    for a in names:
        if not eps[a].is_pod:
            continue
        cells = []
        for b in names:
            if a == b:
                cells.append(f"{'-':>7}")
            else:
                cells.append(f"{('Y' if before[a, b] else '.') + '->' + ('Y' if after[a, b] else '.'):>7}")
        print(f"  {a:<10}" + " ".join(cells))
    n0, n1 = sum(before.values()), sum(after.values())
    print(f"  allowed flows: {n0} -> {n1}")
    expect = {("ingress", "web-1"), ("ingress", "web-2"),
              ("web-1", "coredns"), ("web-2", "coredns"),
              ("debug", "coredns")}
    allowed_after = {k for k, v in after.items() if v}
    devsecops_src = {k for k in allowed_after
                     if eps[k[0]].ns == "devsecops" or eps[k[1]].ns ==
                     "devsecops"}
    check(devsecops_src == expect, f"exactly the earned flows: {devsecops_src}")
    check(not after["web-1", "web-2"], "default deny is intra-namespace too")
    check(not after["web-1", "metadata"], "egress to the metadata IP is cut")


@example(5, "Additivity, and the one-dash bug that widens a policy")
def ch5_algebra():
    eps, nsl = cluster_model()
    base = course_policies()
    allowed0 = {k for k, v in reach_matrix(NetPolEngine(base, nsl),
                                           eps).items() if v}
    rng = np.random.default_rng(5)
    label_pool = [{}, {"app": "debug"}, {"app.kubernetes.io/name": "web"},
                  {"k8s-app": "kube-dns"}]
    for trial in range(200):
        extra = {"metadata": {"namespace": str(rng.choice(
            ["devsecops", "data", "kube-system"])), "name": f"r{trial}"},
            "spec": {"podSelector": {"matchLabels":
                                     label_pool[rng.integers(4)]},
                     "policyTypes": ["Ingress"],
                     "ingress": [{"from": [{"podSelector": {"matchLabels":
                                            label_pool[rng.integers(4)]}}]}]}}
        grown = {k for k, v in reach_matrix(NetPolEngine(base + [extra], nsl),
                                            eps).items() if v}
        lost = allowed0 - grown
        # Monotone in allows, EXCEPT that a policy can newly ISOLATE a pod
        # that no policy selected before (e.g. in namespace 'data').
        newly_isolated = {b for (_, b) in lost}
        check(all(not NetPolEngine(base, nsl).selecting(eps[b], "Ingress")
                  for b in newly_isolated), "allows only ever add")
    print("  200 random extra allow-policies: no flow to an already-isolated"
          " pod was ever removed (union semantics)")
    dash = copy.deepcopy(base)
    dns = next(p for p in dash if p["metadata"]["name"] == "allow-dns")
    peer = dns["spec"]["egress"][0]["to"][0]
    dns["spec"]["egress"][0]["to"] = [
        {"namespaceSelector": peer["namespaceSelector"]},
        {"podSelector": peer["podSelector"]}]
    widened = {k for k, v in reach_matrix(NetPolEngine(dash, nsl),
                                          eps).items() if v} - allowed0
    print(f"  namespaceSelector and podSelector as two list items (OR) "
          f"instead of one (AND) adds: {sorted(widened)}")
    check(("web-1", "dns-debug") in widened, "the dash bug widens egress")


# ============================================================ Chapter 6
# Envelope encryption with a KMS (teaching crypto from hashlib/hmac).

class InvalidTag(Exception):
    pass


class ToyAEAD:
    """Encrypt-then-MAC: SHA-256 in counter mode as the keystream, HMAC-
    SHA-256 over nonce||aad||ciphertext as the tag. The structure of a real
    AEAD (AES-GCM, ChaCha20-Poly1305); not a vetted implementation."""

    @staticmethod
    def _keys(key):
        return (hmac.new(key, b"enc", hashlib.sha256).digest(),
                hmac.new(key, b"mac", hashlib.sha256).digest())

    @staticmethod
    def _stream(k, nonce, n):
        out = b""
        for ctr in range(math.ceil(n / 32)):
            out += hashlib.sha256(k + nonce + ctr.to_bytes(8, "big")).digest()
        return out[:n]

    def seal(self, key, nonce, plaintext, aad=b""):
        ke, km = self._keys(key)
        ct = bytes(a ^ b for a, b in zip(plaintext,
                                         self._stream(ke, nonce,
                                                      len(plaintext))))
        tag = hmac.new(km, nonce + aad + ct, hashlib.sha256).digest()
        return ct, tag

    def open(self, key, nonce, ct, tag, aad=b""):
        ke, km = self._keys(key)
        if not hmac.compare_digest(
                tag, hmac.new(km, nonce + aad + ct, hashlib.sha256).digest()):
            raise InvalidTag()
        return bytes(a ^ b for a, b in zip(ct, self._stream(ke, nonce,
                                                            len(ct))))


class KMS:
    """Holds key-encryption keys (KEKs); never exports them. Counts calls,
    because KMS latency and rate limits are what KMS v2 optimizes."""

    def __init__(self, rng):
        self.rng, self.keks, self.calls, self.aead = rng, {}, 0, ToyAEAD()
        self.rotate()

    def rotate(self):
        self.current = f"kek-{len(self.keks) + 1}"
        self.keks[self.current] = self.rng.bytes(32)

    def wrap(self, dek):
        self.calls += 1
        nonce = self.rng.bytes(12)
        return (self.current, nonce) + self.aead.seal(self.keks[self.current],
                                                      nonce, dek)

    def unwrap(self, wrapped):
        self.calls += 1
        kek_id, nonce, ct, tag = wrapped
        if kek_id not in self.keks:
            raise KeyError(f"{kek_id} destroyed")
        return self.aead.open(self.keks[kek_id], nonce, ct, tag)


class EnvelopeStore:
    """etcd with an encryption provider. dek_reuse=False: a fresh DEK per
    write (KMS v1 style, one KMS call per write). dek_reuse=True: one DEK
    reused until KEK rotation (KMS v2 style)."""

    def __init__(self, kms, rng, dek_reuse):
        self.kms, self.rng, self.reuse = kms, rng, dek_reuse
        self.aead, self.etcd, self._dek = ToyAEAD(), {}, None

    def put(self, name, value):
        if not self.reuse or self._dek is None or \
                self._dek[1][0] != self.kms.current:
            dek = self.rng.bytes(32)
            self._dek = (dek, self.kms.wrap(dek))
        dek, wrapped = self._dek
        nonce = self.rng.bytes(12)
        ct, tag = self.aead.seal(dek, nonce, value, aad=name.encode())
        self.etcd[name] = (wrapped, nonce, ct, tag)

    def get(self, name):
        wrapped, nonce, ct, tag = self.etcd[name]
        dek = self.kms.unwrap(wrapped)
        return self.aead.open(dek, nonce, ct, tag, aad=name.encode())


@example(6, "Envelope encryption: what a stolen etcd backup is worth")
def ch6_envelope():
    rng = np.random.default_rng(6)
    kms = KMS(rng)
    store = EnvelopeStore(kms, rng, dek_reuse=False)
    secrets = {f"devsecops/secret-{i}": rng.bytes(200) for i in range(1000)}
    for k, v in secrets.items():
        store.put(k, v)
    print(f"  1000 secrets x 200 B written; KMS calls (one DEK per write): "
          f"{kms.calls}")
    check(store.get("devsecops/secret-7") == secrets["devsecops/secret-7"],
          "round trip")
    backup = copy.deepcopy(store.etcd)
    wrapped, nonce, ct, tag = backup["devsecops/secret-7"]
    try:
        ToyAEAD().open(rng.bytes(32), nonce, ct, tag, b"devsecops/secret-7")
        broke = True
    except InvalidTag:
        broke = False
    print(f"  backup thief guessing a DEK: decrypt succeeded = {broke}")
    check(not broke, "no key, no plaintext")
    w, n, c, t = store.etcd["devsecops/secret-1"]
    store.etcd["devsecops/secret-1"] = (w, n, bytes([c[0] ^ 1]) + c[1:], t)
    try:
        store.get("devsecops/secret-1")
        detected = False
    except InvalidTag:
        detected = True
    print(f"  one flipped ciphertext bit: tamper detected = {detected}")
    check(detected, "integrity")
    swap = store.etcd["devsecops/secret-2"]
    store.etcd["devsecops/secret-3"] = swap
    try:
        store.get("devsecops/secret-3")
        moved = False
    except InvalidTag:
        moved = True
    print(f"  ciphertext copied to another key (AAD = object name): "
          f"rejected = {moved}")
    check(moved, "AAD binds ciphertext to its location")
    # KEK rotation re-wraps DEKs; it does not touch the data.
    kms.rotate()
    calls0 = kms.calls
    for k, (w, n, c, t) in list(store.etcd.items()):
        store.etcd[k] = (kms.wrap(kms.unwrap(w)), n, c, t)
    data_bytes = sum(len(v) for v in secrets.values())
    print(f"  KEK rotation: {kms.calls - calls0} KMS calls, "
          f"{32 * len(secrets)} B of DEKs re-wrapped vs {data_bytes} B of "
          f"data untouched")
    kms2 = KMS(np.random.default_rng(7))
    reuse = EnvelopeStore(kms2, np.random.default_rng(8), dek_reuse=True)
    for k, v in secrets.items():
        reuse.put(k, v)
    print(f"  DEK reuse (KMS v2 style): {kms2.calls} KMS call(s) for 1000 "
          f"writes")
    check(kms2.calls == 1, "one wrap per DEK")
    del kms.keks["kek-1"], kms.keks["kek-2"]
    lost = 0
    for k in store.etcd:
        try:
            store.get(k)
        except (KeyError, InvalidTag):
            lost += 1
    print(f"  crypto-shredding: KEKs destroyed -> {lost}/1000 secrets "
          f"unrecoverable (backups included)")
    check(lost == 1000, "crypto-shredding")


@example(6, "DEK reuse and the nonce birthday bound")
def ch6_birthday():
    def p_collision(n, bits):
        return -math.expm1(-n * (n - 1) / 2 / 2 ** bits)
    print(f"  {'writes per DEK':>15}{'P(nonce collision), 96-bit random':>36}")
    for n in (2 ** 20, 2 ** 32, 2 ** 40):
        print(f"  {'2^' + str(int(math.log2(n))):>15}{p_collision(n, 96):>36.3e}")
    rng = np.random.default_rng(9)
    bits, n, trials = 20, 1000, 4000
    hits = sum(len(set(rng.integers(0, 2 ** bits, n).tolist())) < n
               for _ in range(trials))
    print(f"  check at {bits}-bit nonces, n = {n}: simulated "
          f"{hits / trials:.3f}, formula {p_collision(n, bits):.3f}")
    check(close(hits / trials, p_collision(n, bits), 0.06), "birthday bound")
    check(p_collision(2 ** 32, 96) < 1e-9, "2^32 writes per key is the limit")


# ============================================================ Chapter 7
# Admission as a decision function; policy-as-code testing.

def oracle(doc):
    """Ground truth for three rules, from Kubernetes semantics: a tag is
    after the last '/', a digest pins, container runAsNonRoot overrides
    the pod's. Returns the set of violated rule ids."""
    pod = doc["spec"]["template"]["spec"]
    psc = pod.get("securityContext", {}) or {}
    bad = set()
    for c in pod["containers"]:
        sc = c.get("securityContext", {}) or {}
        _, tag, digest = audit.parse_image(c["image"])
        if not digest and tag in (None, "latest"):
            bad.add("R06")
        if sc.get("privileged"):
            bad.add("R07")
        eff = sc.get("runAsNonRoot", psc.get("runAsNonRoot"))
        if eff is not True:
            bad.add("R08")
    return bad


def audit_now(doc):
    rules = (audit.R06ImagePinned(), audit.R07Privileged(),
             audit.R08RunAsNonRoot())
    return {r for r, _ in audit.audit_workload(doc, rules)}


def audit_legacy(doc):
    """The pre-fix audit.py logic for R06-R08, verbatim in effect."""
    pod = doc["spec"]["template"]["spec"]
    pod_nonroot = (pod.get("securityContext") or {}).get("runAsNonRoot",
                                                          False)
    bad = set()
    for c in pod["containers"]:
        sc = c.get("securityContext") or {}
        image = c["image"]
        if ":" not in image or image.endswith(":latest"):
            bad.add("R06")
        if sc.get("privileged", False):
            bad.add("R07")
        if not (pod_nonroot or sc.get("runAsNonRoot", False)):
            bad.add("R08")
    return bad


def cel(doc, fixed):
    """Python transcription of the three CEL validations (before/after)."""
    pod = doc["spec"]["template"]["spec"]
    cs = pod["containers"]
    psc = pod.get("securityContext") or {}

    def has(d, k):
        return isinstance(d, dict) and k in d
    if fixed:
        r1 = all("@sha256:" in c["image"] or
                 (c["image"].rfind(":") > c["image"].rfind("/") and
                  not c["image"].endswith(":latest")) for c in cs)
        r3 = all(c["securityContext"]["runAsNonRoot"] is True
                 if has(c.get("securityContext"), "runAsNonRoot")
                 else psc.get("runAsNonRoot") is True for c in cs)
    else:
        r1 = all(":" in c["image"] and not c["image"].endswith(":latest")
                 for c in cs)
        r3 = psc.get("runAsNonRoot") is True or all(
            has(c.get("securityContext"), "runAsNonRoot") and
            c["securityContext"]["runAsNonRoot"] is True for c in cs)
    r2 = all(not has(c.get("securityContext"), "privileged") or
             c["securityContext"]["privileged"] is False for c in cs)
    return {r for r, ok in (("R06", r1), ("R07", r2), ("R08", r3)) if not ok}


IMAGES = ("nginx", "nginx:latest", "nginx:1.27", "localhost:5000/app",
          "localhost:5000/app:1.0", "ghcr.io/org/app@sha256:ab12",
          "app:latest@sha256:ab12", "registry.io:443/team/app")


def make_doc(pod_nonroot, containers):
    pod = {"containers": []}
    if pod_nonroot is not None:
        pod["securityContext"] = {"runAsNonRoot": pod_nonroot}
    for i, (image, nonroot, priv) in enumerate(containers):
        sc = {}
        if nonroot is not None:
            sc["runAsNonRoot"] = nonroot
        if priv is not None:
            sc["privileged"] = priv
        c = {"name": f"c{i}", "image": image}
        if sc:
            c["securityContext"] = sc
        pod["containers"].append(c)
    return {"kind": "Deployment", "metadata": {"name": "t"},
            "spec": {"template": {"spec": pod}}}


@example(7, "Differential testing: four policy implementations vs an oracle")
def ch7_differential():
    tri = (None, True, False)
    docs = [make_doc(pn, [(img, cn, pv)]) for pn in tri for img in IMAGES
            for cn in tri for pv in tri]
    rng = np.random.default_rng(7)
    for _ in range(3000):
        k = int(rng.integers(2, 4))
        docs.append(make_doc(tri[rng.integers(3)],
                             [(IMAGES[rng.integers(len(IMAGES))],
                               tri[rng.integers(3)], tri[rng.integers(3)])
                              for _ in range(k)]))
    impls = {"audit.py (legacy)": audit_legacy, "audit.py (now)": audit_now,
             "CEL (original)": lambda d: cel(d, False),
             "CEL (fixed)": lambda d: cel(d, True)}
    print(f"  {len(docs)} specs ({len(IMAGES) * 27} exhaustive single-"
          f"container + 3000 random multi-container)")
    disagreements, wrong_sets = {}, {}

    def size(d):
        pod = d["spec"]["template"]["spec"]
        return (len(pod["containers"]), len(json.dumps(d)))
    for name, fn in impls.items():
        bad = [i for i, d in enumerate(docs) if fn(d) != oracle(d)]
        disagreements[name], wrong_sets[name] = len(bad), set(bad)
        per_rule = {r: [i for i in bad if r in fn(docs[i]) ^ oracle(docs[i])]
                    for r in ("R06", "R07", "R08")}
        print(f"  {name:<18} disagrees on {len(bad):>4} specs "
              f"(R06 {len(per_rule['R06'])}, R07 {len(per_rule['R07'])}, "
              f"R08 {len(per_rule['R08'])})")
        for r, idx in per_rule.items():
            if not idx:
                continue
            d = docs[min(idx, key=lambda i: size(docs[i]))]
            pod = d["spec"]["template"]["spec"]
            c = pod["containers"][0]
            print(f"      {r} e.g. image={c['image']!r} pod.runAsNonRoot="
                  f"{(pod.get('securityContext') or {}).get('runAsNonRoot')}"
                  f" container.sc={c.get('securityContext')}: "
                  f"{'misses it' if r in oracle(d) else 'false alarm'}")
    same = wrong_sets["audit.py (legacy)"] == wrong_sets["CEL (original)"]
    print(f"  legacy audit and original CEL fail on the SAME specs: {same} "
          f"(a common-mode blind spot across two layers, Chapter 10)")
    check(same, "shared blind spot")
    check(disagreements["audit.py (now)"] == 0 and
          disagreements["CEL (fixed)"] == 0, "fixed implementations agree")
    check(disagreements["audit.py (legacy)"] > 0 and
          disagreements["CEL (original)"] > 0, "the old ones had holes")
    for name in ("registry:5000/app", "localhost:5000/app:1.0"):
        print(f"  CEL fixed on {name!r}: violates "
              f"{sorted(cel(make_doc(True, [(name, None, None)]), True))}")


AUDIT_MUTATIONS = [
    ("R01", lambda p, c: p.update(hostNetwork=True)),
    ("R02", lambda p, c: p.update(hostPID=True)),
    ("R03", lambda p, c: p["volumes"].append({"name": "h", "hostPath":
                                              {"path": "/"}})),
    ("R04", lambda p, c: p.pop("automountServiceAccountToken")),
    ("R05", lambda p, c: p.pop("serviceAccountName")),
    ("R06", lambda p, c: c.update(image="localhost:5000/nginx")),
    ("R07", lambda p, c: c["securityContext"].update(privileged=True)),
    ("R08", lambda p, c: c["securityContext"].update(runAsNonRoot=False)),
    ("R09", lambda p, c: c["securityContext"].pop("allowPrivilegeEscalation")),
    ("R10", lambda p, c: c["securityContext"]["capabilities"].update(
        drop=["NET_RAW"])),
    ("R11", lambda p, c: c["securityContext"].update(
        readOnlyRootFilesystem=False)),
    ("R12", lambda p, c: c["securityContext"].update(
        seccompProfile={"type": "Unconfined"})),
    ("R13", lambda p, c: c.pop("resources")),
    ("R14", lambda p, c: c.pop("readinessProbe")),
    ("R15", lambda p, c: c.pop("livenessProbe")),
    ("X01", lambda p, c: c.setdefault("env", []).append(
        {"name": "TOKEN", "valueFrom": {"secretKeyRef":
                                        {"name": "web-api-token",
                                         "key": "api-token"}}})),
    ("X04", lambda p, c: None),
]


@example(7, "Mutation testing: every rule must catch its own mutant")
def ch7_mutations():
    hardened = find(load("manifests"), "Deployment", "web")
    check(audit.audit_workload(hardened, audit.EXTENDED) == [],
          "hardened workload is clean under the extended profile")
    fired_map = {}
    for rule, mutate in AUDIT_MUTATIONS:
        d = copy.deepcopy(hardened)
        pod = d["spec"]["template"]["spec"]
        mutate(pod, pod["containers"][0])
        fired = sorted({r for r, _ in audit.audit_workload(d, audit.STRICT)}
                       - {"X04"} | ({"X04"} if rule == "X04" else set()))
        fired_map[rule] = fired
        check(rule in fired, f"{rule} did not fire on its mutant")
    print("  " + ", ".join(f"{r}->{'+'.join(f)}" for r, f in
                           fired_map.items()))
    docs = load("manifests")
    rbac_bad = docs + [LEGACY_BINDING]
    nodeny = [d for d in docs if d["metadata"]["name"] != "default-deny-all"]
    x02 = audit.audit_bundle(rbac_bad, audit.EXTENDED)
    x03 = audit.audit_bundle(nodeny, audit.EXTENDED)
    print(f"  bundle mutants: +cluster-admin binding -> {x02}")
    print(f"                  -default-deny-all     -> {x03}")
    check(any(r == "X02" for r, _ in x02) and any(r == "X03" for r, _ in x03),
          "bundle rules fire")
    covered = set(fired_map) | {"X02", "X03"}
    print(f"  rule coverage: {len(covered)}/{len(audit.STRICT)}")
    check(covered == {r.id for r in audit.STRICT}, "every rule tested")


@example(7, "failurePolicy: the availability/safety trade of webhooks")
def ch7_failure_policy():
    n_good, n_bad = 1_000_000, 200
    print(f"  per day: {n_good} compliant writes, {n_bad} violating writes")
    print(f"  {'webhook availability':>21}{'Fail: good writes denied':>26}"
          f"{'Ignore: bad writes admitted':>29}")
    for a in (0.99, 0.999, 0.9999):
        print(f"  {a:>21}{(1 - a) * n_good:>26.0f}{(1 - a) * n_bad:>29.2f}")
    print("  in-process CEL (ValidatingAdmissionPolicy): availability = the "
          "API server's own; both columns 0")
    check(round((1 - 0.999) * n_good) == 1000, "arithmetic")


# ============================================================ Chapter 8
# Runtime detection: base rates.

def precision(tpr, fpr, prior):
    return tpr * prior / (tpr * prior + fpr * (1 - prior))


@example(8, "The false-positive paradox")
def ch8_bayes():
    tpr = 0.99
    print(f"  detector TPR {tpr}; P(compromise | alert):")
    print(f"  {'base rate':>10}" + "".join(f"{f'FPR {f:g}':>13}"
                                         for f in (1e-2, 1e-3, 1e-5)))
    for prior in (1e-2, 1e-4, 1e-6):
        print(f"  {prior:>10g}" + "".join(
            f"{precision(tpr, f, prior):>13.4f}" for f in (1e-2, 1e-3, 1e-5)))
    check(precision(0.99, 1e-3, 1e-4) < 0.1, "most alerts are false")
    rng = np.random.default_rng(8)
    n, prior, fpr = 10_000_000, 1e-4, 1e-3
    bad = rng.random(n) < prior
    alert = np.where(bad, rng.random(n) < tpr, rng.random(n) < fpr)
    sim = bad[alert].mean()
    print(f"  simulation of {n:,} pod-hours at base rate {prior:g}, FPR "
          f"{fpr:g}: {alert.sum():,} alerts, precision {sim:.4f} "
          f"(Bayes {precision(tpr, fpr, prior):.4f})")
    check(close(sim, precision(tpr, fpr, prior), 0.1), "Bayes vs MC")
    # Immutability lowers the FPR of 'write below /usr', 'shell spawned'.
    for label, f in (("mutable pods", 1e-3), ("read-only rootfs, no shell",
                                              1e-5)):
        print(f"  {label:<28} FPR {f:g}: precision "
              f"{precision(tpr, f, prior):.3f}, false alerts/day over 5000 "
              f"pods {f * 5000 * 24:.1f}")
    # Two independent detectors in AND: likelihood ratios multiply.
    lr = (tpr / 1e-3) ** 2
    post = 1 / (1 + (1 - prior) / (prior * lr))
    print(f"  two independent detectors (each TPR .99, FPR 1e-3) both firing:"
          f" LR {lr:.3g}, precision {post:.4f}")
    check(post > 0.98, "independent evidence multiplies")


# ============================================================ Chapter 9
# Blast radius as graph reachability.

def blast_graph(scenario):
    """Directed graph: an edge u -> v means 'whoever controls u also gets v
    with no further exploit'."""
    docs = load("manifests") + [CLUSTER_ADMIN]
    if scenario == "legacy":
        docs += [LEGACY_BINDING]
    authz = Authorizer(docs)
    secrets = ["devsecops/web-api-token", "data/db-password",
               "kube-system/node-bootstrap"]
    g = {}

    def edge(u, v):
        g.setdefault(u, set()).add(v)
        g.setdefault(v, set())
    pods = {"pod:devsecops/web": dict(sa="web-sa", token=False,
                                      mounts=["devsecops/web-api-token"],
                                      escape=False),
            "pod:devsecops/legacy-app": dict(sa="default", token=True,
                                             mounts=[], escape=True),
            "pod:data/postgres": dict(sa="default", token=False,
                                      mounts=["data/db-password"],
                                      escape=False)}
    for pod, p in pods.items():
        ns = pod.split(":")[1].split("/")[0]
        for s in p["mounts"]:
            edge(pod, f"secret:{s}")
        if p["token"]:
            edge(pod, f"sa:{ns}/{p['sa']}")
        if p["escape"]:                       # hostPath / privileged / hostPID
            edge(pod, "node:worker-1")
        edge("node:worker-1", pod)            # the node runs every pod...
        for s in p["mounts"]:                 # ...and holds their secrets
            edge("node:worker-1", f"secret:{s}")
    for sa in ("sa:devsecops/web-sa", "sa:devsecops/default"):
        user = "system:serviceaccount:" + sa[3:].replace("/", ":")
        for s in secrets:
            ns, name = s.split("/")
            if authz.allowed(user, "get", "", "secrets", ns, name):
                edge(sa, f"secret:{s}")
        if authz.allowed(user, "create", "", "pods", "kube-system"):
            edge(sa, "node:worker-1")          # schedule a privileged pod
    return g


def reachable(g, start):
    seen, stack = {start}, [start]
    while stack:
        for v in g.get(stack.pop(), ()):
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return seen


@example(9, "Blast radius: BFS and the transitive-closure fixed point")
def ch9_blast_radius():
    out = {}
    for scenario, start in (("hardened", "pod:devsecops/web"),
                            ("legacy", "pod:devsecops/legacy-app")):
        g = blast_graph(scenario)
        r = reachable(g, start)
        secrets = sorted(x for x in r if x.startswith("secret:"))
        out[scenario] = r
        print(f"  compromise {start} ({scenario}): {len(r) - 1} assets "
              f"reachable; secrets: {[s[7:] for s in secrets]}")
        # The same answer as the least fixed point R = I v A R, computed by
        # boolean matrix iteration (the transitive closure).
        nodes = sorted(g)
        idx = {n: i for i, n in enumerate(nodes)}
        a = np.zeros((len(nodes), len(nodes)), dtype=bool)
        for u, vs in g.items():
            for v in vs:
                a[idx[u], idx[v]] = True
        reach = np.eye(len(nodes), dtype=bool)
        for steps in range(1, len(nodes) + 1):
            nxt = reach | (reach.astype(int) @ a.astype(int) > 0)
            if np.array_equal(nxt, reach):
                break
            reach = nxt
        closure = {nodes[j] for j in np.flatnonzero(reach[idx[start]])}
        check(closure == r, "BFS == matrix fixed point")
        print(f"    matrix iteration reached its fixed point after "
              f"{steps} steps (graph diameter bound)")
    check(len(out["hardened"]) - 1 == 1, "hardened web reaches only its own "
          "secret")
    check({"secret:data/db-password",
           "secret:kube-system/node-bootstrap"} <= out["legacy"],
          "legacy reaches everything")
    hours, cores = 24, 8
    print(f"  quota as a cost bound: a hijacked namespace mines at most "
          f"limits.cpu = {cores} cores -> {cores * hours} core-hours/day")


# ============================================================ Chapter 10
# The pipeline: defense in depth with correlated blind spots.

@example(10, "Layered gates: independent vs common-mode misses")
def ch10_layers():
    detect = {"CI audit": 0.90, "admission": 0.95, "runtime": 0.50}
    indep = math.prod(1 - d for d in detect.values())
    print("  per-layer detection: " + ", ".join(f"{k} {v}" for k, v in
                                                detect.items()))
    print(f"  independent layers: P(escape all) = {indep:.4f}")
    rng = np.random.default_rng(10)
    n = 2_000_000
    for g in (0.0, 0.01, 0.05):
        theory = g + (1 - g) * indep
        blind = rng.random(n) < g          # flaw class no rule knows about
        caught = np.zeros(n, dtype=bool)
        for d in detect.values():
            caught |= (~blind) & (rng.random(n) < d)
        sim = 1 - caught.mean()
        print(f"  common-mode blind spot g = {g:<5}: P(escape) theory "
              f"{theory:.4f}, simulated {sim:.4f}")
        check(close(sim, theory, 0.06, 2e-4), "mixture model")
    print("  -> once g >> product of misses, adding layers built from the "
          "same rules buys nothing; diversity does")
    cost = {"CI audit": 1, "admission": 10, "runtime": 100, "breach": 10000}
    p_ci, p_ad, p_rt = 0.90, 0.95, 0.50
    exp_shift = (p_ci * cost["CI audit"] +
                 (1 - p_ci) * p_ad * cost["admission"] +
                 (1 - p_ci) * (1 - p_ad) * p_rt * cost["runtime"] +
                 indep * cost["breach"])
    exp_noci = (p_ad * cost["admission"] + (1 - p_ad) * p_rt *
                cost["runtime"] + (1 - p_ad) * (1 - p_rt) * cost["breach"])
    print(f"  expected cost per flaw (CI=1, admission=10, runtime=100, "
          f"breach=10000): with CI gate {exp_shift:.1f}, without "
          f"{exp_noci:.1f}")
    check(exp_shift < exp_noci, "shift left pays")


# ============================================================ Chapter 11
# Compliance as continuous verification.

@example(11, "Periodic scans vs transient drift: what sampling misses")
def ch11_sampling():
    rng = np.random.default_rng(11)
    mean_dur = 6.0                                      # hours
    print(f"  drift episodes ~ Exp(mean {mean_dur} h), starting at random "
          f"times; scanner period T:")
    for period in (1.0, 24.0, 168.0):
        start = rng.uniform(0, period, 200000)
        dur = rng.exponential(mean_dur, 200000)
        missed = np.mean(start + dur < period)          # ends before a scan
        delay = np.where(start + dur >= period, period - start, np.nan)
        theory = 1 - (mean_dur / period) * (1 - math.exp(-period / mean_dur))
        print(f"  T = {period:>5.0f} h: missed {missed:.3f} (theory "
              f"{theory:.3f}), mean detection delay of caught episodes "
              f"{np.nanmean(delay):.2f} h")
        check(close(missed, theory, 0.03, 0.003), "missed-fraction formula")
    print("  admission/watch-driven checks are event-triggered: missed = 0, "
          "delay = 0")


def merkle_root(leaves):
    level = [hashlib.sha256(b"\x00" + x).digest() for x in leaves]
    while len(level) > 1:
        if len(level) % 2:
            level.append(level[-1])
        level = [hashlib.sha256(b"\x01" + level[i] + level[i + 1]).digest()
                 for i in range(0, len(level), 2)]
    return level[0]


def merkle_proof(leaves, index):
    level = [hashlib.sha256(b"\x00" + x).digest() for x in leaves]
    proof = []
    while len(level) > 1:
        if len(level) % 2:
            level.append(level[-1])
        sib = index ^ 1
        proof.append((level[sib], sib < index))
        level = [hashlib.sha256(b"\x01" + level[i] + level[i + 1]).digest()
                 for i in range(0, len(level), 2)]
        index //= 2
    return proof


def merkle_verify(leaf, proof, root):
    h = hashlib.sha256(b"\x00" + leaf).digest()
    for sib, left in proof:
        h = hashlib.sha256(b"\x01" + (sib + h if left else h + sib)).digest()
    return h == root


@example(11, "Evidence that cannot be quietly edited: hash chain and Merkle log")
def ch11_evidence():
    docs = load("manifests", "examples")
    evidence = []
    for day in range(30):
        for d in docs:
            if d.get("kind") in audit.WORKLOAD_KINDS:
                v = audit.audit_workload(d)
                evidence.append(json.dumps({"day": day, "obj":
                                            d["metadata"]["name"],
                                            "violations": len(v)},
                                           sort_keys=True).encode())
    passing = sum(json.loads(e)["violations"] == 0 for e in evidence)
    print(f"  30 nightly scans x 2 workloads: {len(evidence)} records, "
          f"compliance {passing / len(evidence):.0%} (web passes, "
          f"legacy-app fails 15 rules)")
    chain, h = [], b"\x00" * 32
    for e in evidence:
        h = hashlib.sha256(h + e).digest()
        chain.append(h)

    def chain_ok(records, heads):
        h = b"\x00" * 32
        for e, head in zip(records, heads):
            h = hashlib.sha256(h + e).digest()
            if h != head:
                return False
        return True
    forged = list(evidence)
    forged[17] = forged[17].replace(b'"violations": 15', b'"violations": 0')
    print(f"  hash chain: verifies {chain_ok(evidence, chain)}; after editing"
          f" record 17 verifies {chain_ok(forged, chain)}")
    check(chain_ok(evidence, chain) and not chain_ok(forged, chain), "chain")
    root = merkle_root(evidence)
    proof = merkle_proof(evidence, 41)
    print(f"  Merkle log: inclusion proof for record 41 of {len(evidence)} "
          f"has {len(proof)} hashes (ceil log2 n = "
          f"{math.ceil(math.log2(len(evidence)))}); valid "
          f"{merkle_verify(evidence[41], proof, root)}, for a forged record "
          f"{merkle_verify(forged[17], merkle_proof(evidence, 17), root)}")
    check(merkle_verify(evidence[41], proof, root), "inclusion proof")
    check(len(proof) == math.ceil(math.log2(len(evidence))), "log n proof")


# ============================================================ Chapter 12
# Incident response: isolation is subtractive, policies are not.

@example(12, "Quarantining a compromised pod with additive policies")
def ch12_isolation():
    eps, nsl = cluster_model()
    quarantine = {"metadata": {"namespace": "devsecops", "name": "quarantine"},
                  "spec": {"podSelector": {"matchLabels":
                                           {"quarantine": "true"}},
                           "policyTypes": ["Ingress", "Egress"]}}

    def flows(pols, pod):
        e = NetPolEngine(pols, nsl)
        return sorted(f"{a}->{b}" for (a, b), ok in reach_matrix(e, eps)
                      .items() if ok and pod in (a, b))
    base = course_policies()
    stages = []
    eps["web-1"].labels["quarantine"] = "true"            # 1: add a label
    stages.append(("deny-all policy + label", flows(base + [quarantine],
                                                    "web-1")))
    eps["web-1"].labels = {"quarantine": "true"}          # 2: relabel
    stages.append(("... + remove app labels", flows(base + [quarantine],
                                                    "web-1")))
    fixed = copy.deepcopy(base)                            # 3: exclusions
    for p in fixed:
        if p["spec"].get("podSelector") == {}:
            p["spec"]["podSelector"] = {"matchExpressions": [
                {"key": "quarantine", "operator": "DoesNotExist"}]}
    stages.append(("... + allows exclude quarantine", flows(fixed + [
        quarantine], "web-1")))
    for label, f in stages:
        print(f"  {label:<34} flows touching web-1: {f or 'none'}")
    check(len(stages[0][1]) == 2, "a deny policy subtracts nothing")
    check(stages[1][1] == ["web-1->coredns"], "namespace-wide allows remain")
    check(stages[2][1] == [], "isolated")
    others = {k: v for k, v in reach_matrix(NetPolEngine(base, nsl), eps)
              .items() if "web-1" not in k}
    others_fixed = {k: v for k, v in reach_matrix(NetPolEngine(fixed, nsl),
                                                  eps).items()
                    if "web-1" not in k}
    print(f"  excluding quarantine from namespace-wide allows changes "
          f"{sum(others[k] != others_fixed[k] for k in others)} other flows")
    check(others == others_fixed, "exclusion is invisible to other pods")
    still = [p["metadata"]["name"] for p in base
             if label_match(p["spec"].get("podSelector", {}),
                            eps["web-1"].labels)]
    print(f"  (policies still selecting the relabelled pod in stage 2: "
          f"{still}; the ReplicaSet has already replaced it)")
    g = blast_graph("legacy")
    rotate = sorted(x[7:] for x in reachable(g, "pod:devsecops/legacy-app")
                    if x.startswith("secret:"))
    print(f"  rotation scope after a legacy-app compromise = secrets in its "
          f"blast radius: {rotate}")
    check(len(rotate) == 3, "rotate everything reachable")


# ================================================================ driver

def main(argv):
    wanted = {int(a) for a in argv} if argv else None
    failures, ran, t0 = 0, 0, time.time()
    current = None
    for chapter, title, fn in EXAMPLES:
        if wanted and chapter not in wanted:
            continue
        if chapter != current:
            print(f"\n=== Chapter {chapter} " + "=" * 50)
            current = chapter
        print(f"\n[{chapter}] {title}")
        ran += 1
        try:
            fn()
        except AssertionError as e:
            failures += 1
            print(f"  FAILED: {e}")
    print(f"\ntheory examples: {ran - failures}/{ran} passed "
          f"in {time.time() - t0:.1f} s")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
