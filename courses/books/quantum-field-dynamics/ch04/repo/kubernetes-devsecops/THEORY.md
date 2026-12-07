# Scalable Kubernetes for DevSecOps — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) teaches *which* controls to apply and
*where* the pipeline enforces them. This companion supplies the theory
underneath: threat models as algebra, least privilege as a lattice, the
exact evaluation semantics of RBAC and NetworkPolicy, why content
addressing and signatures make a supply chain verifiable, envelope
encryption, admission as a composed decision function, Bayes' theorem for
runtime detection, blast radius as graph reachability, and compliance as
a sampling problem. It follows the same twelve chapters.

Each chapter has **Theory**, **Worked examples** (code from
[`theory_examples.py`](theory_examples.py) and its *actual* output),
**Exercises** (answers folded), and a **Test sketch**.

```bash
make theory                     # all worked examples, self-checking (~1 s)
python3 theory_examples.py 5    # one chapter
make audit-extended             # the audit with the cross-object rules
```

Nothing here needs a cluster. The mechanisms (RBAC authorization,
NetworkPolicy evaluation, Pod Security levels, envelope encryption,
admission) are modelled directly from their specifications, and
`tools/audit.py` is reused through its `Rule` interface. The cryptography
is **teaching cryptography**: Lamport signatures and an
encrypt-then-MAC AEAD built from `hashlib`/`hmac`. Each is structurally
right and small enough to read, and none is a substitute for a vetted
library. Everything is seeded and reproducible.

Three threads run through the chapters:

1. **Security policies are predicates over declarative state**, so they
   compose like logic: AND across admission validators, OR across RBAC
   grants and NetworkPolicy allows. Most surprises come from forgetting
   which connective applies.
2. **Monotone semantics cannot subtract.** RBAC and NetworkPolicy only
   union grants. Least privilege is therefore a choice of *small
   generators*, and incident response cannot "add a deny" (Chapter 12).
3. **Layers fail together when they share assumptions.** The differential
   test in Chapter 7 found the same holes in the audit and in the CEL
   policy, which is the common-mode failure of Chapter 10.

## Table of Contents

1. [Threat modelling: STRIDE and attack trees](#chapter-1--threat-modelling-stride-and-attack-trees)
2. [Supply chain: digests, signatures, SLSA, SBOM](#chapter-2--supply-chain-digests-signatures-slsa-sbom)
3. [Pod hardening: least privilege as a lattice](#chapter-3--pod-hardening-least-privilege-as-a-lattice)
4. [RBAC: evaluation semantics](#chapter-4--rbac-evaluation-semantics)
5. [Network policy: set algebra and reachability](#chapter-5--network-policy-set-algebra-and-reachability)
6. [Secrets: envelope encryption and KMS](#chapter-6--secrets-envelope-encryption-and-kms)
7. [Admission: decision functions and policy testing](#chapter-7--admission-decision-functions-and-policy-testing)
8. [Runtime security: base rates](#chapter-8--runtime-security-base-rates)
9. [Blast radius as graph reachability](#chapter-9--blast-radius-as-graph-reachability)
10. [The pipeline: defense in depth, quantified](#chapter-10--the-pipeline-defense-in-depth-quantified)
11. [Compliance as continuous verification](#chapter-11--compliance-as-continuous-verification)
12. [Incident response: isolation in a monotone world](#chapter-12--incident-response-isolation-in-a-monotone-world)

[Further reading](#further-reading)

---

## Chapter 1 — Threat Modelling: STRIDE and Attack Trees

### Theory

**STRIDE is a basis of violated properties.** Each letter is the negation
of one security property:

| Threat | Property violated | Kubernetes example |
|---|---|---|
| **S**poofing | authentication | stolen ServiceAccount token |
| **T**ampering | integrity | re-pushed image tag, writable rootfs |
| **R**epudiation | non-repudiation | shared `default` SA: "who did it?" |
| **I**nformation disclosure | confidentiality | secret in env var, flat network |
| **D**enial of service | availability | no limits, no quota |
| **E**levation of privilege | authorization | privileged container, wildcard RBAC |

Mapping every control to the letters it addresses turns "are we covered?"
into a matrix. Empty rows are gaps, and heavily covered rows show where
effort concentrates.

**Attack trees are AND/OR formulas.** A goal is an OR over ways to reach
it, and each way is an AND of steps. Evaluating the tree bottom-up needs
two algebras.

* **Cheapest attack (attacker effort).** OR → `min` and AND → `+`. This
  is the tropical (min-plus) semiring, the same algebra as shortest paths.
* **Success probability.** OR → `1 − Π(1 − p)` and AND → `Π p`, valid when
  sub-attacks are independent. Shared leaves break independence. They are
  the attack-tree analogue of common-cause failures.

**Minimal cut sets.** Expanding the formula to disjunctive normal form
and removing non-minimal terms gives the *minimal cut sets*: the minimal
sets of leaves that together reach the goal. This is the same object as
in reliability fault-tree analysis. A control *blocks* a cut set if it
falsifies one of its leaves, and choosing the fewest controls that block
every cut set is a **minimum hitting set**. That problem is NP-hard in
general (it is set cover in disguise), but trivial at threat-model sizes.
Cut sets that no control blocks are the residual risk. They should be
small and *known*.

### Worked examples

The rule → STRIDE relation for all 19 audit rules:

```
[1] STRIDE coverage of the audit rules
  category                  baseline R01-R15  + extended X01-X04
  S Spoofing                               2                   2
  T Tampering                              3                   4
  R Repudiation                            1                   1
  I Information disclosure                 3                   5
  D Denial of service                      3                   3
  E Elevation of privilege                 9                  10
  categories no baseline rule addresses: none
```

Elevation dominates: Pod Security is mostly about privilege. Repudiation
has a single static control (R05, a dedicated SA). The rest of
non-repudiation is runtime evidence, meaning audit logs (Chapter 8) and
signed provenance (Chapter 2).

An attack tree for "read the web API token" (`AnyOf`/`AllOf`/`Leaf` behind
one `AttackNode` interface):

```
[1] Attack tree: P(success), cheapest path, minimal cut sets
  controls                   P(success)  min cost
  none                           0.5828         3
  all five                       0.3000         5
  minimal cut sets (5):
    {API token mounted, RCE in web pod, SA may get secrets}
    {RCE in web pod, container escape}
    {RCE in web pod, secret readable as file}
    {describe/debug access, secret in env var}
    {etcd backup stolen, etcd not encrypted}
  minimum control set blocking every blockable cut: ['KMS encryption', 'least-privilege RBAC', 'restricted PSA', 'secret as file'] -> P(success) 0.3000
```

Four controls suffice, because `no-automount` and least-privilege RBAC
block the same cut set. The residual 0.30 is the irreducible cut set
`{RCE, secret readable as file}`. An app that needs its secret can leak it
if the app itself is compromised. Hardening shrinks the attack surface to
the application's own trust boundary. It cannot remove that boundary.

### Exercises

1. With only `restricted PSA` enabled, what is P(success), and why does
   the cheapest path not change?
2. Two cut sets share the leaf "RCE in web pod". Is the OR-formula
   `1 − Π(1−p)` an over- or under-estimate, and by how much here?
3. Give a STRIDE classification for "a CI job holds a long-lived
   cluster-admin kubeconfig".

<details><summary>Answers</summary>

1. 0.4913, with the cheapest path still at cost 3. Blocking container
   escape removes one cut set, but the cheapest one, `{debug access,
   secret in env var}` at cost 3, is untouched. Cost is a `min`, so only
   blocking the minimizing branch moves it.
2. It is an over-estimate. The RCE event is shared, so the branches are
   positively correlated, and `P(A ∪ B) = P(A) + P(B) − P(A ∩ B)` with
   `P(A ∩ B) > P(A)P(B)`. Conditioning on RCE gives the exact value:
   `0.3 × (1 − Π over RCE-branches of (1 − p_rest))`, combined with the
   independent branches.
3. S (the credential can be replayed), E (the scope is cluster-admin), and
   R (actions are attributed to the CI identity, not to a person). That is
   why Chapter 10's GitOps pull model removes the credential entirely.
</details>

### Test sketch

```python
def test_cut_sets_are_minimal():
    cuts = token_attack_tree().cut_sets()
    assert not any(a < b for a in cuts for b in cuts)

def test_all_controls_leave_only_the_app_boundary():
    assert token_attack_tree().probability(ALL_CONTROLS) == approx(0.3)

def test_every_rule_has_a_stride_class():
    assert set(RULE_STRIDE) == {r.id for r in audit.STRICT}
```

---

## Chapter 2 — Supply Chain: Digests, Signatures, SLSA, SBOM

### Theory

**Content addressing.** A digest `sha256(blob)` is a *commitment*.
Collision resistance (about 2¹²⁸ work) means no second blob with the same
name can be found. An OCI image is a Merkle DAG: the manifest lists the
config and layer digests, and the config lists layer `diff_ids`. The
manifest digest therefore commits to every byte of the image, and
`pull @sha256:…` verifies all of it by re-hashing. A **tag** is a mutable
*pointer* (a name, like a DNS record), while a digest is a *value*. Pin
values, and treat names as hints.

Parsing the reference correctly is part of the security argument. In
`registry:5000/app` the `:` belongs to the registry's port. A tag is the
text after a `:` that comes **after the last `/`**. The course's audit rule
R06 and CEL rule 1 originally tested "contains `:`". Both accepted
`localhost:5000/app` (which pulls `:latest`) as pinned. Both are now fixed
(Chapter 7 shows how the bug was found).

**Signatures.** A signature scheme `(Gen, Sign, Verify)` is secure if no
efficient adversary, after seeing signatures on messages of its choice,
can produce a valid signature on a new message (EUF-CMA). The **Lamport**
one-time scheme needs only a hash function. The secret key is 256 pairs
of random strings and the public key is their hashes. To sign a 256-bit
digest, reveal one string from each pair according to the bits. Forgery
requires a preimage. It is *one-time* because after `k` signatures, at
each bit position both secrets are known with probability `1 − 2^{1−k}`.
The attacker then only needs a digest that matches at the `≈ 256·2^{1−k}`
constrained positions, so forgery costs about `2^{256·2^{1−k}}` hash
evaluations, which collapses after a handful of uses. Hash-based schemes
used in practice (XMSS, SPHINCS+) put many one-time keys under a Merkle
tree. Sigstore's *keyless* signing reaches the same ephemerality
operationally: a fresh key per signature, a short-lived certificate
binding it to an OIDC identity, and a transparency log (Rekor) recording
the event. A **MAC is not a signature**: whoever can verify can also sign,
so it gives integrity but not non-repudiation (the R in STRIDE).

**SLSA** (Build track, v1.0) is a chain of nested requirement sets:
L1 = provenance exists; L2 = L1 + hosted build platform + signed
provenance; L3 = L2 + isolated builds + signing material unreachable from
tenant build steps. The level is the largest `ℓ` whose requirement set is
satisfied, a monotone function on the powerset of properties. SLSA attests
*how* an artifact was built, not *whether its source is correct*.

**SBOMs** turn "are we affected by CVE-X?" into graph search. The image is
the root of a dependency DAG. A vulnerability is a predicate on
(component, version) nodes, and "affected" means a path exists from the
root to a matching node. That is reachability again (Chapter 9).
Exploitability (VEX) is a further predicate on the path.

### Worked examples

```
[2] Content addressing: digests are Merkle roots, tags are pointers
  manifest digest            sha256:4b09db41c07785d2...
  one byte changed in layer 2 sha256:3c5a613d7ba715e3...
  pull-by-digest verification of 5 blobs: OK
  after a tag re-push: 'web:1.27' -> sha256:3c5a613d7ba715e3..., 'web@sha256:4b09db41c07785d2...' still -> sha256:4b09db41c07785d2...
  parse_image('nginx'                 ) -> tag=None, digest=None
  parse_image('nginx:1.27'            ) -> tag='1.27', digest=None
  parse_image('registry:5000/app'     ) -> tag=None, digest=None
  parse_image('registry:5000/app:2.1' ) -> tag='2.1', digest=None
  parse_image('app@sha256:abcd'       ) -> tag=None, digest='sha256:abcd'
```

`LamportSigner` and `HmacSigner` implement one `Signer` interface:

```
[2] Signatures: Lamport one-time keys, and why one-time matters
  Lamport: signature 8192 B, public key 16384 B; verify(image) = True, verify(tampered) = False
  key used  1x: positions with one secret known = 256 -> forgery work ~2^256
  key used  2x: positions with one secret known = 138 -> forgery work ~2^138
  key used  4x: positions with one secret known =  28 -> forgery work ~2^28
  key used  8x: positions with one secret known =   1 -> forgery work ~2^1
  key used 12x: positions with one secret known =   0 -> forgery work ~2^0
  forged a valid signature on 'evil-image-0' after 1 tries
  HMAC: the verifier's key signs too -> verify(forged by verifier) = True
```

The decay matches `256·2^{1−k}` (128, 32, 2 expected for k = 2, 4, 8).
The forgery was real: a signature assembled from leaked halves for a
message the key never signed, accepted by `verify`.

```
[2] SLSA build levels as nested requirement sets
  laptop docker build                    SLSA Build L0
  laptop + provenance file               SLSA Build L1
  CI, unsigned provenance                SLSA Build L1
  CI, platform-signed                    SLSA Build L2
  hardened CI (isolated, OIDC keyless)   SLSA Build L3
  isolated builds, no provenance         SLSA Build L0

[2] SBOM: transitive vulnerability reachability and SBOM diff
  web-image -> nginx@1.27.0 -> openssl@3.3.1: CVE-A (high)
  web-image -> alpine-base@3.20.1 -> busybox@1.36.1: CVE-C (medium)
  SBOM diff after rebuild: removed ['busybox@1.36.1', 'openssl@3.3.1'], added ['busybox@1.37.0', 'openssl@3.3.2']
```

(zlib 1.3.1 is past the advisory's fixed version 1.2.12, so version-range
matching, not name matching, decides.)

### Exercises

1. Why does pinning `image:tag@sha256:…` make the tag purely decorative,
   and which admission check makes that safe?
2. Derive the expected number of single-known positions after `k` Lamport
   signatures, and the `k` at which forgery costs under 2⁴⁰.
3. A team signs images with a long-lived cosign key stored in CI secrets.
   Which SLSA Build level can they reach, and what breaks L3?

<details><summary>Answers</summary>

1. The runtime resolves the digest and ignores the tag. It is safe only if
   admission verifies a signature or attestation *over the digest*, so
   the bytes are pinned and their origin is proven.
2. Per position, `P(exactly one value seen) = 2·2^{−k}`, so the expectation
   is `256·2^{1−k}`. That is below 40 once `2^{1−k} < 0.156`, i.e. `k ≥ 4`
   (32 positions, ~2³² work), which is effectively broken.
3. L2 at best, and only if the *platform* signs provenance. A key readable
   by tenant build steps violates "signing material inaccessible to
   user-defined steps", so a compromised build step can sign anything.
</details>

### Test sketch

```python
@pytest.mark.parametrize("ref,tag,digest", [("nginx", None, None), ("registry:5000/app", None, None),
                                            ("registry:5000/app:2.1", "2.1", None)])
def test_parse_image(ref, tag, digest): assert parse_image(ref)[1:] == (tag, digest)

def test_merkle_commitment():
    d1, _ = oci_image(layers, cmd); d2, _ = oci_image(flip_one_byte(layers), cmd)
    assert d1 != d2

def test_lamport_tamper_and_reuse():
    s = LamportSigner(b"seed"); sig = s.sign(m)
    assert s.verify(m, sig) and not s.verify(m + b"x", sig)

def test_slsa_is_cumulative():
    assert slsa_build_level({"hosted_builder", "isolated_builds"}) == 0
```

---

## Chapter 3 — Pod Hardening: Least Privilege as a Lattice

### Theory

**Privilege vectors.** Each security-relevant field of a pod spec has a
natural order from less to more privilege: `runAsNonRoot: true <
unset/false`, `privileged: false < true`, `seccomp: RuntimeDefault <
unset < Unconfined`, capabilities ordered by set inclusion, volume types
`emptyDir/secret/… < hostPath`, and so on. A pod is a point in the
*product* of these orders. The product of lattices is a lattice:

```
x ≤ y  ⇔  x_i ≤ y_i ∀i        x ∨ y = (max_i)        x ∧ y = (min_i)
```

**Profiles are down-sets.** Each Pod Security Standard level is a set of
per-control bounds, so it is a principal down-set `↓P` in this lattice, and
the three levels form a chain `restricted ⊂ baseline ⊂ privileged`.
Admission is a monotone predicate: if `x ≤ y` and `y` is admitted, so is
`x`. The **least admitting level** of a pod is the join over controls of
"least level allowing this field's value". This is why a single field
(say `hostPath`) decides the outcome.

**Least privilege** means choosing the *least* element of the set of
configurations under which the application still works. The functional
requirements form an up-set (anything more privileged also works), and
the least privilege configuration is its minimum. When requirements come
from several sources (containers, sidecars), the requirement is their
join.

**Override is not join.** Container-level `securityContext` fields
*override* pod-level ones. The effective value is
`container if set else pod`, which is not monotone in the pod field. A
policy that checks "pod says non-root OR container says non-root"
computes the join of two *declarations*, not the *effective* value, and
admits a pod-level `true` with a container-level `false`. This was the
second hole Chapter 7's differential test found, in both `audit.py` R08
and CEL rule 3, now fixed. R12 (seccomp) had the same override hole.

PSA's `enforce` mode applies to **Pods**. For workload objects
(Deployments and so on) PSA only `warn`s and `audit`s, because the pod is
what runs. That is why the CEL policy targets Deployments: it rejects the
object a human applied, rather than letting a ReplicaSet fail to create
pods later.

### Worked example

`pod_requirements()` encodes the main baseline and restricted controls and
returns the join:

```
[3] Pod Security levels as a join over per-control requirements
  web         least admitting level: restricted binding controls: -
  legacy-app  least admitting level: privileged binding controls: hostNetwork, hostPID, hostPath volume host-root, [app] privileged
  join/meet bounds and absorption verified on 100 random pairs of 6-control privilege vectors
```

The hardened Deployment sits at the bottom of the chain. The
counter-example needs `privileged` for four independent reasons, so fixing
any one of them changes nothing: the join is a max.

### Exercises

1. Show that admission by a level is monotone, and give a field for which
   a naive policy would *not* be monotone.
2. A pod has an nginx container (needs `NET_BIND_SERVICE` to bind :80) and
   a log-shipper sidecar (needs nothing). What is the least privilege
   capability set per container, and what is the pod's level?
3. Why must `runAsUser: 0` with `runAsNonRoot: true` be rejected, and at
   what layer is it rejected?

<details><summary>Answers</summary>

1. A level is a product of per-field upper bounds, and `x ≤ y ≤ bound`
   implies `x ≤ bound`. A policy on *declared* pod-level `runAsNonRoot`
   is not monotone in the effective privilege, because a container
   override can raise privilege while the declaration stays "safe".
2. nginx: `drop: [ALL], add: [NET_BIND_SERVICE]`. Sidecar: `drop: [ALL]`.
   Both are within `restricted`, which allows exactly
   `NET_BIND_SERVICE` to be added. Better still, make nginx listen on
   8080, as the course does.
3. The fields contradict each other: the image or spec asks for uid 0 while
   demanding non-root. The kubelet refuses to start the container
   (`CreateContainerConfigError`), and `restricted` PSA rejects
   `runAsUser: 0` at admission, which is earlier and better.
</details>

### Test sketch

```python
def test_levels():
    assert pod_requirements(spec_of("web"))[0] == "restricted"
    assert pod_requirements(spec_of("legacy-app"))[0] == "privileged"

def test_container_override_counts():
    pod = {"securityContext": {"runAsNonRoot": True},
           "containers": [{"name": "c", "securityContext": {"runAsNonRoot": False}}]}
    assert pod_requirements(pod)[0] != "restricted"

@given(vectors(), vectors())
def test_lattice_laws(a, b):
    assert all(a <= join(a, b)) and join(a, meet(a, b)) == a
```

---

## Chapter 4 — RBAC: Evaluation Semantics

### Theory

A request is a tuple `(user, groups, verb, apiGroup, resource,
subresource, namespace, name)`. RBAC allows it iff

```
∃ binding b with subject ∈ b.subjects,
∃ rule r ∈ role(b.roleRef):  verb ∈ r.verbs ∧ apiGroup ∈ r.apiGroups ∧
                              resource ∈ r.resources ∧ (r.resourceNames = ∅ ∨ name ∈ r.resourceNames)
(with "*" matching anything; a RoleBinding scopes even a ClusterRole to its namespace)
```

Four consequences follow from the shape of this formula.

* **No negation, so monotone.** Adding bindings or rules can only add
  permissions. The map from "set of bindings" to "set of allowed tuples"
  preserves unions (a lattice homomorphism into a powerset). There is no
  "everything except secrets", so least privilege is achieved by small
  *generators*, never by subtraction.
* **`resourceNames` narrows only named requests.** `get web-config` can
  match it. A plain `list configmaps` and a `create` carry no name, so a
  name-restricted rule never authorizes them. The course's Role grants
  exactly one tuple.
* **Escalation prevention is a subset test.** You may create or update a
  Role granting `P` only if you already hold `P` (or hold the `escalate`
  verb), and you may bind it only if you hold `P` (or `bind`). Delegation
  can never increase privilege, which is the reference-monitor property
  that keeps a namespace admin from minting cluster-admin.
* **Least privilege from evidence.** The audit log yields the observed
  request tuples. The least Role covering them is their join in the
  generalization lattice (name ⊑ `*`, single verb ⊑ verb set). Tools such
  as audit2rbac compute it. One caveat specific to this course: it
  consumes `web-config` through `envFrom`, which the **kubelet** resolves
  with its own credentials, and the pod has no token. The app's own
  observed API calls are the empty set, so its least Role is *no Role*.
  The manifest's Role is kept to show the shape of a minimal grant, and
  its comment now says so.

### Worked example

`Authorizer` implements the formula over the course's RBAC objects plus a
"fix the permission error" binding of the `default` SA to cluster-admin:

```
[4] RBAC: union semantics, can-i --list, and least privilege
  can web-sa   get    configmaps/web-config      -> yes
  can web-sa   get    configmaps/other-config    -> no
  can web-sa   list   configmaps/*               -> no
  can web-sa   get    secrets/web-api-token      -> no
  can default  get    secrets/web-api-token      -> yes
  can default  create rolebindings/*             -> yes
  permission tuples (verb x resource, of 35): web-sa 1, default SA with the 'fix' binding 35
  web-sa may grant [('get', 'configmaps'), ('get', 'secrets')]? False (needs a superset of the grant)
  minimal Role from 40 audit-log events: [('get', 'configmaps', 'web-config')]
  ...and with envFrom (kubelet reads the ConfigMap) the app's own observed API calls are []: the least grant is no Role at all
```

The example also asserts monotonicity: the permission set without the bad
binding is a subset of the set with it.

### Exercises

1. Write the minimal Role for an app that lists and watches *its own pods*
   (label-selected). Can RBAC restrict it to its own pods?
2. Why is `create pods` in a namespace equivalent to reading every Secret
   in that namespace?
3. A ClusterRole with `aggregationRule` gains rules whenever a matching
   ClusterRole is created. What does that do to the monotonicity argument
   for review?

<details><summary>Answers</summary>

1. `verbs: [list, watch], resources: [pods]`. RBAC cannot filter by
   label. Label selectors are not part of the authorization tuple, so the
   app can see every pod in the namespace. Narrower visibility needs a
   separate namespace or an admission/proxy layer.
2. A new pod can mount any Secret in its namespace as a volume or env var
   and run any image that prints it. Pod creation is therefore an edge to
   every namespace Secret in the blast-radius graph (Chapter 9).
3. The effective permission set becomes a function of *other* objects, so
   reviewing the Role alone is insufficient. It is still monotone (union),
   but the generators are distributed. Audit `can-i --list` on the
   effective result.
</details>

### Test sketch

```python
def test_one_grant():
    assert can_i_list(authz, WEB_SA, "devsecops", "web-config") == {("get", "configmaps")}

def test_resource_names_do_not_grant_list():
    assert not authz.allowed(WEB_SA, "list", "", "configmaps", "devsecops")

def test_monotone_in_bindings():
    assert can_i_list(Authorizer(docs), U, ns) <= can_i_list(Authorizer(docs + [extra]), U, ns)
```

---

## Chapter 5 — Network Policy: Set Algebra and Reachability

### Theory

For each pod `p` and direction `d ∈ {Ingress, Egress}`, define the
selecting set `S_d(p) = {policies in p's namespace whose podSelector
matches p and whose policyTypes contain d}`. Then

```
isolated_d(p) = S_d(p) ≠ ∅
allowed_d(p)  = Universe                                   if not isolated_d(p)
              = ⋃_{π ∈ S_d(p)} ⋃_{rule ∈ π.d} Peers(rule) × Ports(rule)   otherwise
flow(s → t, port) ⇔ (t, port) ∈ allowed_Egress(s)  ∧  (s, port) ∈ allowed_Ingress(t)
```

The algebra has these properties.

* **Union, never difference.** Once a pod is isolated, every additional
  rule can only grow `allowed`. Policies are order-independent and
  conflict-free, with no precedence puzzles, but also *no deny*.
* **Isolation is the only subtractive act**, and it is triggered by
  *selection*, not by rules. `default-deny-all` is a policy that selects
  everything and allows nothing. Its effect is purely to flip `isolated`.
* **Within one peer, selectors intersect. Across list items, they
  union.** `{namespaceSelector: A, podSelector: B}` means "pods matching B
  in namespaces matching A". Two list items `- namespaceSelector: A` and
  `- podSelector: B` mean "any pod in A, *or* pods matching B in my own
  namespace". One YAML dash turns ∩ into ∪, a classic widening bug.
* **Both ends must agree.** A flow needs egress at the source *and*
  ingress at the destination. Policies are evaluated per connection, and
  reply packets of an allowed connection are implicitly allowed. Traffic
  from the node (kubelet probes) is generally allowed by CNIs.
  `ipBlock` is meant for cluster-external addresses.
* **AdminNetworkPolicy** (cluster-scoped, with priorities and explicit
  `Deny`) deliberately breaks monotonicity, so that platform teams *can*
  subtract. Chapter 12 shows why you would want that.

### Worked examples

`NetPolEngine` implements the definition above and evaluates the course's
three policies, parsed from `04-networkpolicy.yaml`, on a small cluster
model:

```
[5] Reachability before and after the course's policies
  rows = source, columns = destination; Y = allowed (before -> after)
              web-1   web-2   debug ingress coredns dns-deb postgre metadat interne
  web-1           -    Y->.    Y->.    Y->.    Y->Y    Y->.    Y->.    Y->.    Y->.
  web-2        Y->.       -    Y->.    Y->.    Y->Y    Y->.    Y->.    Y->.    Y->.
  debug        Y->.    Y->.       -    Y->.    Y->Y    Y->.    Y->.    Y->.    Y->.
  ingress      Y->Y    Y->Y    Y->.       -    Y->Y    Y->Y    Y->Y    Y->Y    Y->Y
  coredns      Y->.    Y->.    Y->.    Y->Y       -    Y->Y    Y->Y    Y->Y    Y->Y
  dns-debug    Y->.    Y->.    Y->.    Y->Y    Y->Y       -    Y->Y    Y->Y    Y->Y
  postgres     Y->.    Y->.    Y->.    Y->Y    Y->Y    Y->Y       -    Y->Y    Y->Y
  allowed flows: 56 -> 25
```

Every flow touching `devsecops` is now one of five *earned* flows: ingress
→ web ×2 and three DNS lookups. Web replicas cannot reach each other,
because default deny is also intra-namespace, and the cloud metadata IP is
unreachable. The other namespaces are untouched, because policies are
namespace-scoped.

```
[5] Additivity, and the one-dash bug that widens a policy
  200 random extra allow-policies: no flow to an already-isolated pod was ever removed (union semantics)
  namespaceSelector and podSelector as two list items (OR) instead of one (AND) adds: [('debug', 'dns-debug'), ('web-1', 'dns-debug'), ('web-2', 'dns-debug')]
```

### Exercises

1. Prove that adding an allow policy that selects only already-isolated
   pods never removes a flow. Which flows *can* a new allow policy remove?
2. Write the egress policy that lets web pods reach `postgres:5432` in
   namespace `data` and nothing else. What must exist in `data` for the
   flow to work?
3. Why is "allow egress to 0.0.0.0/0 except 169.254.169.254/32" weaker
   than it looks in clouds that also expose metadata on link-local IPv6
   or via a node-local proxy?

<details><summary>Answers</summary>

1. For an isolated pod, `allowed` is a union over selecting policies, and
   adding a term to a union cannot shrink it. A new policy can remove
   flows only by *newly isolating* a pod no policy selected before. The
   simulator checks exactly this distinction.
2. `podSelector: {app.kubernetes.io/name: web}`, `policyTypes: [Egress]`,
   `egress: [{to: [{namespaceSelector: {matchLabels:
   {kubernetes.io/metadata.name: data}}, podSelector: {matchLabels:
   {app: postgres}}}], ports: [{port: 5432, protocol: TCP}]}]`, as one
   peer element. In `data`, either nothing isolates postgres, or an
   ingress policy there allows the web pods. Both ends must agree.
3. `ipBlock` is a set of addresses, not a set of services. Other
   addresses for the same service (IPv6 `fd00:ec2::254`, a host-network
   proxy reached through the node IP) are outside the `except`.
   Default-deny plus explicit allows is the robust form.
</details>

### Test sketch

```python
def test_earned_flows_only():
    after = reach_matrix(NetPolEngine(course_policies(), ns_labels), eps)
    assert flows_touching(after, "devsecops") == EXPECTED_FIVE

@given(random_allow_policy())
def test_union_semantics(extra):
    assert allowed(base) - allowed(base + [extra]) <= flows_to_newly_isolated(extra)

def test_dash_bug_widens():
    assert ("web-1", "dns-debug") in allowed(split_peer(allow_dns)) - allowed(base)
```

---

## Chapter 6 — Secrets: Envelope Encryption and KMS

### Theory

**The envelope.** Each object (or each epoch of writes) is encrypted under
a random **data-encryption key** (DEK) with an AEAD. The DEK is stored next
to the ciphertext, *wrapped* (encrypted) under a **key-encryption key**
(KEK) that never leaves the KMS or HSM:

```
etcd record = (kek_id, Wrap_KEK(DEK), nonce, AEAD_DEK(secret; AAD = etcd key))
```

* **Confidentiality reduces to the KEK.** Without a KMS `unwrap`, an etcd
  snapshot is ciphertext. The KMS sees only 32-byte DEKs, never data.
  Access to the KMS is audited and revocable, which is what "a backup is
  no longer your secrets" means.
* **Integrity and binding.** The AEAD tag detects tampering. Using the
  object's storage key as associated data means a ciphertext moved to
  another key fails to open. An attacker with write access to etcd cannot
  swap secrets between objects.
* **Rotation is cheap.** Rotating the KEK re-wraps DEKs (`O(#DEKs × 32 B)`)
  and never touches data. Destroying a KEK **crypto-shreds** everything
  under it, backups included.
* **KMS v1 vs v2.** v1 created a DEK per write, one KMS round trip per
  write, which bottlenecks at scale. v2 reuses a DEK (seed) across writes
  and derives per-write keys from it, cutting KMS calls to roughly one per
  rotation. Reuse raises the **nonce-collision** question. With random
  `b`-bit nonces, the birthday bound gives
  `P(collision among n) ≈ 1 − exp(−n²/2^{b+1})`. For AES-GCM's 96 bits the
  conservative limit is 2³² messages per key (`P ≈ 1.2×10⁻¹⁰`). A GCM nonce
  collision leaks the XOR of the two plaintexts and the authentication
  key. KMS v2's per-write key derivation sidesteps the limit.
* **Provider order.** In `EncryptionConfiguration` the first provider
  encrypts new writes, and reads try every listed provider. Migration is
  therefore: add the new provider first, rewrite all Secrets (read + write
  re-encrypts), and only then remove the old one.

The rest of DOCUMENTATION's list (RBAC first, files not env, external
managers) bounds *who can ask for the plaintext*. Encryption at rest
bounds *what a stolen disk is worth*. They are independent controls in
Chapter 1's sense: they block different cut sets.

### Worked examples

`ToyAEAD` (SHA-256 counter-mode keystream, HMAC-SHA-256 tag), a `KMS` that
never exports KEKs, and an `EnvelopeStore` standing in for etcd:

```
[6] Envelope encryption: what a stolen etcd backup is worth
  1000 secrets x 200 B written; KMS calls (one DEK per write): 1000
  backup thief guessing a DEK: decrypt succeeded = False
  one flipped ciphertext bit: tamper detected = True
  ciphertext copied to another key (AAD = object name): rejected = True
  KEK rotation: 2000 KMS calls, 32000 B of DEKs re-wrapped vs 200000 B of data untouched
  DEK reuse (KMS v2 style): 1 KMS call(s) for 1000 writes
  crypto-shredding: KEKs destroyed -> 1000/1000 secrets unrecoverable (backups included)

[6] DEK reuse and the nonce birthday bound
   writes per DEK   P(nonce collision), 96-bit random
             2^20                           6.939e-18
             2^32                           1.164e-10
             2^40                           7.629e-06
  check at 20-bit nonces, n = 1000: simulated 0.376, formula 0.379
```

The bound is checked by simulation at a width where collisions are
observable.

### Exercises

1. How many writes under one DEK keep the 96-bit collision probability
   below 2⁻³²?
2. An attacker has etcd *write* access but no KMS access. What can they
   still do to Secrets?
3. Why do env-var secrets defeat encryption at rest regardless of the
   KMS?

<details><summary>Answers</summary>

1. `n²/2⁹⁷ ≈ 2⁻³²` gives `n ≈ 2^{32.5}`. That is why 2³² is the usual
   limit.
2. They can delete secrets (denial of service), roll back to an older
   ciphertext for the same key (replay, which the AAD does not prevent),
   or corrupt them. They can neither read nor forge new values.
   Versioning or rotation detects rollback.
3. Encryption at rest protects etcd. Env vars live in the pod spec as
   seen by the kubelet, in `/proc/<pid>/environ`, in crash dumps and in
   child processes, all after decryption. The threat moved, not the
   storage.
</details>

### Test sketch

```python
def test_roundtrip_and_tamper():
    store.put("ns/a", b"v"); assert store.get("ns/a") == b"v"
    flip_bit(store.etcd["ns/a"]); assert raises(InvalidTag, store.get, "ns/a")

def test_aad_binds_location():
    store.etcd["ns/b"] = store.etcd["ns/a"]; assert raises(InvalidTag, store.get, "ns/b")

def test_rotation_touches_only_deks():
    kms.rotate(); rewrap_all(store); assert all_plaintexts_unchanged(store)

def test_birthday_formula(): assert simulated(bits=20, n=1000) == approx(.379, rel=.06)
```

---

## Chapter 7 — Admission: Decision Functions and Policy Testing

### Theory

**Admission is a composed function.** For a write request,

```
admit(req) = validate( mutate_k ∘ … ∘ mutate_1 (req) )
validate(x) = schema(x) ∧ ⋀_i VAP_i(x) ∧ ⋀_j webhook_j(x) ∧ PSA(x)
```

Mutation is *sequential* and order-dependent. The API server may reinvoke
mutators when a later one changes the object, so mutators should be
idempotent. Validation is a *conjunction*, so order-independent: any
"deny" denies. A DevSecOps gate in CI is the same predicate evaluated
earlier, and the design goal is **one policy, two evaluation points**.
CI gives fast feedback, and admission gives enforcement against anyone
who skipped CI.

**failurePolicy is a fail-open / fail-closed choice.** A webhook that is
unavailable with probability `1 − a` either denies everything (`Fail`:
availability cost `(1−a)·N_good`) or admits everything (`Ignore`: safety
cost `(1−a)·N_bad`). In-process CEL (`ValidatingAdmissionPolicy`) removes
the dependency, which is the main argument for it beyond latency.

**Testing policy code.** Policies are programs, and they have bugs:

1. *Table tests.* Known-good and known-bad fixtures (`make audit`,
   `make audit-bad`).
2. *Mutation testing.* For every rule, a minimal mutant of the
   known-good manifest that must trigger it. Rule coverage is measurable.
3. *Differential testing against an oracle.* Write the intended semantics
   once, independently ("a tag is after the last `/`"; "the container
   value overrides the pod's"), then compare every implementation
   (`audit.py`, the CEL rules) against it on exhaustively enumerated and
   random inputs. Disagreements are bugs in one of them, and a shrinker
   picks the smallest counterexample.

Step 3 found two real holes in this course, **each present identically in
both enforcement layers**:

* *Registry ports.* `localhost:5000/app` contains `:`, so both the audit
  and CEL rule 1 treated it as tagged. It actually pulls `:latest`.
* *Container override.* With pod `runAsNonRoot: true` and container
  `runAsNonRoot: false`, the container runs as whatever the image says,
  and both the audit R08 and CEL rule 3 passed it.

Both are fixed. `audit.py` now parses image references (`parse_image`)
and uses effective values (`effective`), the same fix that closes R12's
seccomp override. The CEL rules use `lastIndexOf` and a per-container
conditional. The fixed CEL has been verified against the Python model
here, not against a live API server.

### Worked examples

```
[7] Differential testing: four policy implementations vs an oracle
  3216 specs (216 exhaustive single-container + 3000 random multi-container)
  audit.py (legacy)  disagrees on 1427 specs (R06 977, R07 0, R08 624)
      R06 e.g. image='localhost:5000/app' pod.runAsNonRoot=None container.sc=None: misses it
      R08 e.g. image='nginx' pod.runAsNonRoot=True container.sc={'runAsNonRoot': False}: misses it
  audit.py (now)     disagrees on    0 specs (R06 0, R07 0, R08 0)
  CEL (original)     disagrees on 1427 specs (R06 977, R07 0, R08 624)
      R06 e.g. image='localhost:5000/app' pod.runAsNonRoot=None container.sc=None: misses it
      R08 e.g. image='nginx' pod.runAsNonRoot=True container.sc={'runAsNonRoot': False}: misses it
  CEL (fixed)        disagrees on    0 specs (R06 0, R07 0, R08 0)
  legacy audit and original CEL fail on the SAME specs: True (a common-mode blind spot across two layers, Chapter 10)
  CEL fixed on 'registry:5000/app': violates ['R06']
  CEL fixed on 'localhost:5000/app:1.0': violates []
```

Mutation testing through `audit.py`'s `Rule` interface, across all three
profiles (`baseline ⊂ extended ⊂ strict`):

```
[7] Mutation testing: every rule must catch its own mutant
  R01->R01, R02->R02, R03->R03, R04->R04, R05->R05, R06->R06, R07->R07, R08->R08, R09->R09, R10->R10, R11->R11, R12->R12, R13->R13, R14->R14, R15->R15, X01->X01, X04->X04
  bundle mutants: +cluster-admin binding -> [('X02', 'ClusterRoleBinding/legacy-fix-perms: binds cluster-admin')]
                  -default-deny-all     -> [('X03', "namespace 'devsecops' has no default-deny Ingress"), ('X03', "namespace 'devsecops' has no default-deny Egress")]
  rule coverage: 19/19
```

Each mutant triggers *only* its own rule: the rules are orthogonal on this
manifest. The X04 mutant is the identity, because the hardened manifest
pins by tag, which the `strict` profile rejects.

```
[7] failurePolicy: the availability/safety trade of webhooks
  per day: 1000000 compliant writes, 200 violating writes
   webhook availability  Fail: good writes denied  Ignore: bad writes admitted
                   0.99                     10000                         2.00
                  0.999                      1000                         0.20
                 0.9999                       100                         0.02
  in-process CEL (ValidatingAdmissionPolicy): availability = the API server's own; both columns 0
```

**The Rule interface.** `tools/audit.py` now defines `Rule` with three
abstract families. `PodRule` runs once per pod spec, `ContainerRule` once
per container with the pod context, and `BundleRule` once over every
object, for cross-object policy such as RBAC (X02) and default-deny
presence (X03). A profile is a tuple of rule instances. The default
profile is the original R01–R15, and its output is byte-identical to the
pre-refactor tool on every input in the repository.

### Exercises

1. Neither `audit.py` nor the CEL rules inspect `initContainers` or
   `ephemeralContainers`. Write the differential test that exposes this.
   Which layer still catches a privileged init container?
2. A mutating webhook adds `seccompProfile: RuntimeDefault` to pods that
   lack it. Should the CI audit R12 then be relaxed?
3. Make CEL rule 2 (no privileged) robust to `initContainers` without
   failing on pods that have none.

<details><summary>Answers</summary>

1. Extend the generator with an `initContainers` list and the oracle to
   iterate `containers + initContainers`. Every spec with a privileged
   init container then disagrees. PSA `restricted` still rejects the
   *pod*, because PSA checks all container types. That is defense in depth
   working as designed, but the Deployment itself would be admitted.
2. No. CI checks the artifact in Git, and admission mutation is invisible
   there. Relaxing R12 makes the Git state and the cluster state diverge,
   which breaks drift detection and review. Prefer to put the default in
   the manifest, and keep the mutator as a safety net.
3. `(has(object.spec.template.spec.initContainers) ?
   object.spec.template.spec.initContainers : []).all(c, ...)` ANDed with
   the existing `containers.all(...)`.
</details>

### Test sketch

```python
@pytest.mark.parametrize("impl", [audit_now, lambda d: cel(d, fixed=True)])
def test_matches_oracle_exhaustively(impl):
    assert all(impl(d) == oracle(d) for d in exhaustive_single_container_specs())

@pytest.mark.parametrize("rule,mutate", AUDIT_MUTATIONS)
def test_rule_catches_mutant(rule, mutate):
    assert rule in fired_rules(mutated(hardened(), mutate), audit.STRICT)

def test_default_profile_output_unchanged():
    assert run("tools/audit.py examples") == GOLDEN_AUDIT_BAD_OUTPUT
```

---

## Chapter 8 — Runtime Security: Base Rates

### Theory

A detector fires with true-positive rate `TPR = P(alert | attack)` and
false-positive rate `FPR = P(alert | benign)`. What the on-call engineer
needs is the **precision** `P(attack | alert)`, and Bayes gives

```
P(attack | alert) = TPR·π / (TPR·π + FPR·(1 − π))
posterior odds    = prior odds × LR,       LR = TPR / FPR
```

with base rate `π`. Compromises are rare (`π` of 10⁻⁴ to 10⁻⁶ per
pod-hour), so the `FPR·(1−π)` term dominates unless `FPR ≲ π`. A detector
that is "99% accurate" produces alerts that are mostly false. This is the
false-positive paradox, and it decides whether a SOC drowns.

There are two levers, and the course pulls both.

* **Lower the FPR by making benign behaviour quiet.** "Shell spawned in
  container" or "write below `/usr`" are noisy on mutable pods (debug
  sessions, package installs) and near-silent on immutable ones
  (read-only rootfs, no shell in the image, no token). Immutability is
  *detection engineering*: it moves the benign distribution away from the
  rule's threshold.
* **Multiply independent evidence.** Likelihood ratios of conditionally
  independent detectors multiply. Requiring two such signals squares the
  LR. The caveat is the same correlation problem as everywhere. Detectors
  watching the same syscall stream are not independent, and naive-Bayes
  combination then overstates confidence.

### Worked example

```
[8] The false-positive paradox
  detector TPR 0.99; P(compromise | alert):
   base rate     FPR 0.01    FPR 0.001    FPR 1e-05
        0.01       0.5000       0.9091       0.9990
      0.0001       0.0098       0.0901       0.9083
       1e-06       0.0001       0.0010       0.0901
  simulation of 10,000,000 pod-hours at base rate 0.0001, FPR 0.001: 10,996 alerts, precision 0.0885 (Bayes 0.0901)
  mutable pods                 FPR 0.001: precision 0.090, false alerts/day over 5000 pods 120.0
  read-only rootfs, no shell   FPR 1e-05: precision 0.908, false alerts/day over 5000 pods 1.2
  two independent detectors (each TPR .99, FPR 1e-3) both firing: LR 9.8e+05, precision 0.9899
```

Going from 120 false alerts a day to 1.2 is the difference between a
muted channel and a page someone answers.

### Exercises

1. At `π = 10⁻⁴`, what FPR gives precision 0.5?
2. Two detectors share 80% of their false positives (they trigger on the
   same benign event). Estimate the combined FPR and precision.
3. Why are Kubernetes audit-log rules such as "workload SA lists secrets"
   among the highest-precision signals?

<details><summary>Answers</summary>

1. Precision 0.5 means `TPR·π = FPR·(1−π)`, so `FPR ≈ 0.99 × 10⁻⁴`, about
   `10⁻⁴`. The FPR must match the base rate.
2. The joint FPR is about `0.8 × 10⁻³ + 0.2 × 10⁻⁶`, roughly `8×10⁻⁴`,
   barely better than one detector. Precision is about
   `0.98·10⁻⁴/(0.98·10⁻⁴ + 8·10⁻⁴) ≈ 0.11`, not 0.99.
3. Their benign rate is nearly zero by construction. Least-privilege SAs
   *cannot* list secrets, so a forbidden or unusual attempt has an FPR
   near 0 while the TPR for post-compromise reconnaissance is high.
   Chapter 4's hygiene is what makes the detector precise.
</details>

### Test sketch

```python
def test_bayes_matches_simulation():
    assert simulated_precision(n=10**7, prior=1e-4, tpr=.99, fpr=1e-3) == approx(precision(.99, 1e-3, 1e-4), rel=.1)

def test_immutability_raises_precision():
    assert precision(.99, 1e-5, 1e-4) > 10 * precision(.99, 1e-3, 1e-4)
```

---

## Chapter 9 — Blast Radius as Graph Reachability

### Theory

Model the cluster as a directed graph. An edge `u → v` means "whoever
controls `u` also controls `v` with no further exploit". Examples: a pod
reads its mounted secrets; a pod with a token acts as its SA; an SA reads
what RBAC grants; a privileged or hostPath pod controls its node; a node
controls every pod on it and their secrets; `create pods` reaches every
Secret in the namespace. The **blast radius** of a compromise at `s` is
the reachable set

```
R(s) = least fixed point of  X = {s} ∪ A(X)
```

computed by BFS in `O(V + E)`. The same set is the row of the transitive
closure `(I ∨ A)^*`, found by boolean matrix iteration (Kleene iteration),
which converges in at most diameter-many steps. Hardening *deletes
edges*: no token, no hostPath, least-privilege RBAC. A namespace boundary
is useful exactly when it is a cut between the attacker and the crown
jewels. The minimum number of edges to delete to separate them is a
min-cut, and by Menger's theorem equals the number of edge-disjoint
attack paths.

Quotas bound a different quantity. A hijacked namespace's *resource*
blast radius (cryptomining) is at most `limits.cpu` cores.

### Worked example

```
[9] Blast radius: BFS and the transitive-closure fixed point
  compromise pod:devsecops/web (hardened): 1 assets reachable; secrets: ['devsecops/web-api-token']
    matrix iteration reached its fixed point after 3 steps (graph diameter bound)
  compromise pod:devsecops/legacy-app (legacy): 7 assets reachable; secrets: ['data/db-password', 'devsecops/web-api-token', 'kube-system/node-bootstrap']
    matrix iteration reached its fixed point after 4 steps (graph diameter bound)
  quota as a cost bound: a hijacked namespace mines at most limits.cpu = 8 cores -> 192 core-hours/day
```

The hardened pod's radius is its own secret, the irreducible cut set of
Chapter 1. The legacy pod reaches the node (privileged + hostPath),
hence every co-located pod and its secrets, *and* through its
auto-mounted `default` token bound to cluster-admin it reaches
everything. Two independent paths, so fixing only one leaves the radius
unchanged. The graph edges use Chapter 4's `Authorizer` directly.

### Exercises

1. Add the edge "SA with `create pods` in namespace N → every Secret in N"
   and recompute the radius for an SA with only `create pods`.
2. The legacy pod has two edge-disjoint paths to `data/db-password`. What
   is the minimum edge cut, and which controls realize it?
3. Why does `automountServiceAccountToken: false` matter even when the SA
   has no RoleBindings?

<details><summary>Answers</summary>

1. The radius becomes every Secret in N, plus every SA whose token Secret
   is in N, plus their RBAC reach, recursively. `create pods` is
   effectively "read all Secrets", which is why it belongs in the same
   review bucket as `get secrets`.
2. Two edges: `pod → node` (drop privileged/hostPath, restricted PSA) and
   `pod → sa:default` (no automount) or `sa → cluster-admin` (remove the
   binding). Any one control alone leaves a path.
3. Graph edges appear *later*. A future RoleBinding to the SA (or to
   `system:serviceaccounts`) silently extends the radius of every pod
   already holding the token. Without the token, the edge never exists.
</details>

### Test sketch

```python
def test_bfs_equals_closure():
    g = blast_graph("legacy"); assert reachable(g, s) == closure_row(g, s)

def test_hardened_radius_is_own_secret():
    assert reachable(blast_graph("hardened"), "pod:devsecops/web") == {
        "pod:devsecops/web", "secret:devsecops/web-api-token"}
```

---

## Chapter 10 — The Pipeline: Defense in Depth, Quantified

### Theory

Model each gate (CI audit, admission, runtime) as a filter that catches a
flaw with probability `d_i`. If misses are independent,

```
P(escape) = Π_i (1 − d_i)
```

and layers multiply. But layers built from the *same rules* share blind
spots. Model this with a common-mode fraction `g` of flaws that belong to
a class no rule knows about:

```
P(escape) = g + (1 − g) Π_i (1 − d_i)
```

Once `g ≫ Π(1 − d_i)`, more layers buy nothing and **diversity** is what
helps: independent implementations, different signal sources (static
config vs syscalls vs audit logs), different authors. This is the
β-factor model of reliability engineering, and Chapter 7 measured a real
instance: `audit.py` and the CEL policy failed on *exactly the same* 1427
specs.

**Shift-left economics.** If fixing a flaw costs `c_i` at stage `i`,
rising roughly an order of magnitude per stage, the expected cost per
flaw is `Σ_i P(first caught at i)·c_i + P(escape)·c_breach`. A cheap,
high-recall CI gate dominates because it moves probability mass to the
cheapest term.

**GitOps pull** applies the reconciliation idea to deployment. The
cluster pulls desired state from Git. CI holds no cluster credential,
which removes the Chapter 1 STRIDE triple (S, E, R) on the CI system, and
drift becomes a measurable difference between Git and live state
(Chapter 11).

### Worked example

```
[10] Layered gates: independent vs common-mode misses
  per-layer detection: CI audit 0.9, admission 0.95, runtime 0.5
  independent layers: P(escape all) = 0.0025
  common-mode blind spot g = 0.0  : P(escape) theory 0.0025, simulated 0.0025
  common-mode blind spot g = 0.01 : P(escape) theory 0.0125, simulated 0.0125
  common-mode blind spot g = 0.05 : P(escape) theory 0.0524, simulated 0.0523
  -> once g >> product of misses, adding layers built from the same rules buys nothing; diversity does
  expected cost per flaw (CI=1, admission=10, runtime=100, breach=10000): with CI gate 27.1, without 262.0
```

### Exercises

1. With `g = 0.05`, what single-layer detection rate gives the same
   P(escape) as all three layers?
2. Why is "the same rules in CI and admission" still the recommended
   setup, given this chapter?
3. Sketch a test that estimates `g` for your policy set.

<details><summary>Answers</summary>

1. `0.0524 = 1 − d`, so `d ≈ 0.948`. One admission layer at 95% is about
   as good as all three when 5% of flaws are invisible to every rule.
2. They serve different *failure* modes, bypass (someone skips CI) and
   latency of feedback, not different *detection* modes. Diversity has to
   come from elsewhere: runtime signals, audit logs, independent review,
   differential testing of the policy code itself.
3. Seed known flaws from incident history and red-team findings, not from
   the rules' own test fixtures, and measure the fraction no layer
   catches. Fixtures written from the rules cannot reveal the rules'
   blind spots.
</details>

### Test sketch

```python
@pytest.mark.parametrize("g", [0, .01, .05])
def test_mixture_model(g):
    assert simulate_escape(g, layers, n=2_000_000) == approx(g + (1-g) * prod(1-d for d in layers), rel=.06)
```

---

## Chapter 11 — Compliance as Continuous Verification

### Theory

A **control** is a predicate over cluster state. **Compliance** at time
`t` is the fraction of (object, control) pairs that hold, and the
meaningful number is its *time average*, not a once-a-year snapshot.
Verification is therefore a *sampling* problem.

A scanner that runs every `T` hours sees a drift episode (started at a
uniformly random phase, lasting `D`) only if the episode is still present
at the next scan. It misses it with probability

```
P(miss) = E[max(0, 1 − D/T)]  =  1 − (m/T)(1 − e^{−T/m})   for D ~ Exp(mean m)
```

The detection delay of caught episodes is at most `T`. Nightly scans miss
most short-lived drift: a `kubectl edit` reverted by GitOps an hour later,
or a debug pod left for a morning. Event-triggered checks (admission,
watch-based policy engines, GitOps diff) have zero miss and zero delay.
This is the level- versus edge-triggered distinction from the sibling
course's reconciliation chapter, applied to auditing.

**Evidence must be tamper-evident.** An auditor needs to know the log was
not edited afterwards.

* A **hash chain** `h_i = H(h_{i−1} ‖ record_i)` makes any edit change
  every later head. Verifying requires a replay, `O(n)`.
* A **Merkle tree** over the records gives `O(log n)` *inclusion proofs*
  ("record r is in the log with root ρ") and consistency proofs between
  log versions. This is the structure of Certificate Transparency and of
  Sigstore's Rekor (Chapter 2). Domain separation (`0x00` for leaves,
  `0x01` for interior nodes) prevents second-preimage tricks between the
  two levels.

### Worked examples

```
[11] Periodic scans vs transient drift: what sampling misses
  drift episodes ~ Exp(mean 6.0 h), starting at random times; scanner period T:
  T =     1 h: missed 0.079 (theory 0.079), mean detection delay of caught episodes 0.49 h
  T =    24 h: missed 0.753 (theory 0.755), mean detection delay of caught episodes 5.55 h
  T =   168 h: missed 0.963 (theory 0.964), mean detection delay of caught episodes 6.04 h
  admission/watch-driven checks are event-triggered: missed = 0, delay = 0

[11] Evidence that cannot be quietly edited: hash chain and Merkle log
  30 nightly scans x 2 workloads: 60 records, compliance 50% (web passes, legacy-app fails 15 rules)
  hash chain: verifies True; after editing record 17 verifies False
  Merkle log: inclusion proof for record 41 of 60 has 6 hashes (ceil log2 n = 6); valid True, for a forged record False
```

A weekly scan misses 96% of six-hour drift episodes. A compliance report
built from it measures the scanner, not the cluster.

### Exercises

1. What scan period misses at most 10% of `Exp(6 h)` drift episodes?
2. Why does the mean detection delay of *caught* episodes stop growing
   with `T`?
3. What does a Merkle *consistency* proof guarantee that an inclusion
   proof does not?

<details><summary>Answers</summary>

1. Solve `1 − (6/T)(1 − e^{−T/6}) = 0.1`, giving `T ≈ 1.29` h, so scans
   would have to run hourly. Watch-driven evaluation is cheaper.
2. Survivorship. An episode is caught iff it is still running when the
   scan comes, `u = T − start` time units after it began. Given capture,
   `u` has density `∝ P(D > u) = e^{−u/m}` on `[0, T]`: an exponential
   truncated at `T`, whose mean tends to `m` = 6 h as `T` grows (6.04 h
   above). Long periods do not delay detection. They just stop detecting.
3. That a later log extends an earlier one, with nothing removed or
   rewritten. An inclusion proof only shows that one record is present in
   one version.
</details>

### Test sketch

```python
@pytest.mark.parametrize("T", [1, 24, 168])
def test_missed_fraction(T):
    assert simulate_missed(T, mean=6) == approx(1 - 6/T * (1 - exp(-T/6)), rel=.03)

def test_hash_chain_detects_edit():
    assert chain_ok(records, heads) and not chain_ok(edit(records, 17), heads)

def test_merkle_inclusion():
    assert merkle_verify(rec[41], merkle_proof(rec, 41), merkle_root(rec))
```

---

## Chapter 12 — Incident Response: Isolation in a Monotone World

### Theory

The first IR move is to *isolate*, and isolation is **subtraction**. But
Chapter 5's semantics are union-only. A new deny-all NetworkPolicy
selecting the compromised pod *adds no restriction* to flows that other
policies already allow for that pod. The pod stays selected by
`allow-web-from-ingress` (label-scoped) and by `allow-dns`
(`podSelector: {}`, everything in the namespace). Effective isolation
therefore has three parts:

1. **Relabel the pod.** Remove its app labels so that it leaves its
   ReplicaSet (which starts a clean replacement and keeps serving), its
   Service endpoints, and every label-scoped allow. The orphaned pod
   stays running for forensics, with its read-only rootfs preserving the
   evidence.
2. **Select it with a deny-all policy**, so that it is isolated in both
   directions even if no other policy selects it.
3. **Design namespace-wide allows to exclude quarantine**, e.g.
   `podSelector: {matchExpressions: [{key: quarantine, operator:
   DoesNotExist}]}`. Otherwise DNS stays open, and DNS is an exfiltration
   channel. Alternatively, use a policy layer with real deny and
   priorities (AdminNetworkPolicy, Cilium or Calico policies).

DOCUMENTATION's earlier "a one-line NetworkPolicy selecting the pod cuts
it off from everything" was not true for this course's own namespace. The
text now describes the procedure above.

**Rotation scope is the blast radius.** Every secret in `R(s)`
(Chapter 9) must be rotated, not just the ones the pod mounts. Short-lived
credentials (Chapter 6's external managers) shrink this set
automatically.

### Worked example

```
[12] Quarantining a compromised pod with additive policies
  deny-all policy + label            flows touching web-1: ['ingress->web-1', 'web-1->coredns']
  ... + remove app labels            flows touching web-1: ['web-1->coredns']
  ... + allows exclude quarantine    flows touching web-1: none
  excluding quarantine from namespace-wide allows changes 0 other flows
  (policies still selecting the relabelled pod in stage 2: ['default-deny-all', 'allow-dns']; the ReplicaSet has already replaced it)
  rotation scope after a legacy-app compromise = secrets in its blast radius: ['data/db-password', 'devsecops/web-api-token', 'kube-system/node-bootstrap']
```

### Exercises

1. Rewrite `allow-dns` so that quarantined pods are excluded, and show that
   it still allows DNS for every other pod.
2. Why relabel instead of deleting the pod?
3. The attacker had the `default` token bound to cluster-admin for ten
   minutes. What is the rotation scope, and what *else* must be checked?

<details><summary>Answers</summary>

1. Replace `podSelector: {}` with `podSelector: {matchExpressions:
   [{key: quarantine, operator: DoesNotExist}]}`. `label_match` is true
   for every pod without the label. The example checks that the rewrite
   changes 0 flows between other pods, while the quarantined pod drops to
   zero flows.
2. Deletion destroys memory, process state and the writable `emptyDir`
   scratch space. Relabelling keeps the evidence while restoring service
   capacity through the ReplicaSet's replacement.
3. Everything cluster-admin reaches: all Secrets in all namespaces, plus
   SA tokens, kubeconfigs and cloud credentials stored as Secrets. Then
   check for *persistence*: new RoleBindings, webhooks, DaemonSets,
   CronJobs, and modified admission policies. The audit log (Chapter 8) is
   the source, and per-workload SAs (Chapter 4) make it attributable.
</details>

### Test sketch

```python
def test_deny_policy_alone_does_not_isolate():
    assert flows(base + [quarantine], "web-1") != []

def test_full_procedure_isolates():
    relabel(pod, {"quarantine": "true"})
    assert flows(exclude_quarantine(base) + [quarantine], "web-1") == []
```

---

## Further reading

- A. Shostack, *Threat Modeling: Designing for Security* (2014). STRIDE in
  depth.
- B. Schneier, "Attack trees", *Dr. Dobb's Journal* (1999).
- W. E. Vesely et al., *Fault Tree Handbook* (NUREG-0492, 1981). Minimal
  cut sets, common-cause failure.
- J. H. Saltzer and M. D. Schroeder, "The protection of information in
  computer systems", *Proceedings of the IEEE* (1975). Least privilege,
  complete mediation, fail-safe defaults.
- D. E. Denning, "A lattice model of secure information flow",
  *Communications of the ACM* (1976).
- B. A. Davey and H. A. Priestley, *Introduction to Lattices and Order*
  (2nd ed., 2002).
- R. S. Sandhu, E. J. Coyne, H. L. Feinstein, C. E. Youman, "Role-based
  access control models", *IEEE Computer* (1996).
- L. Lamport, "Constructing digital signatures from a one-way function",
  SRI technical report CSL-98 (1979).
- R. C. Merkle, "A digital signature based on a conventional encryption
  function", *CRYPTO* (1987).
- D. J. Bernstein et al., "SPHINCS: practical stateless hash-based
  signatures", *EUROCRYPT* (2015).
- J. Katz and Y. Lindell, *Introduction to Modern Cryptography* (3rd ed.,
  2020). EUF-CMA, AEAD, birthday bounds.
- M. Bellare and C. Namprempre, "Authenticated encryption: relations among
  notions and analysis of the generic composition paradigm", *ASIACRYPT*
  (2000). Why encrypt-then-MAC.
- M. Dworkin, *NIST SP 800-38D: Recommendation for GCM* (2007). Nonce and
  invocation limits.
- B. Laurie, A. Langley, E. Kasper, *Certificate Transparency*, RFC 6962
  (2013). Merkle logs, inclusion and consistency proofs.
- Z. Newman, J. S. Meyers, S. Torres-Arias, "Sigstore: software signing
  for everybody", *ACM CCS* (2022).
- S. Torres-Arias et al., "in-toto: providing farm-to-table guarantees for
  bits and bytes", *USENIX Security* (2019).
- S. Axelsson, "The base-rate fallacy and the difficulty of intrusion
  detection", *ACM TISSEC* (2000).
- W. M. McKeeman, "Differential testing for software", *Digital Technical
  Journal* (1998).
- Y. Jia and M. Harman, "An analysis and survey of the development of
  mutation testing", *IEEE TSE* (2011).
- K. Menger, "Zur allgemeinen Kurventheorie", *Fundamenta Mathematicae*
  (1927). Min-cut equals disjoint paths.
- L. Rice, *Container Security* (2020).
- NSA and CISA, *Kubernetes Hardening Guide* (v1.2, 2022).
