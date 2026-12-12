"""Integrity checks and exact replay of the supplied finite reduction witnesses.

The proof basis is the documented CW identities and published primitive schemes;
this is an arithmetic checker, not a formal proof-assistant implementation.
"""
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import time
from . import _resources, load

_AUDITED=set()
_EXACT=set()


def read(path):return json.loads(Path(path).read_text())


def proof_path(s):
    p=Path(s)
    if not p.is_absolute():p=_resources.root()/p
    return p if p.suffix else p.with_suffix('.json')


def audit_supports(value):
    from ._engine.restrictions import audit,verify_completion
    checked=0
    if isinstance(value,dict) and 'local_tensor' in value:
        # S_q packet spec: its own support condition and local identity, not the CW ones.
        from ._engine.strassen_packet import LOCAL_TENSOR,audit as audit_strassen,verify_local
        assert value['local_tensor']==LOCAL_TENSOR,'unknown local tensor'
        key=('strassen',value['m'],tuple(map(tuple,value['rows'])))
        if key not in _AUDITED:audit_strassen(value['rows'],value['m']);_AUDITED.add(key);checked+=1
        key=('strassen-local',value['q'])
        if key not in _AUDITED:verify_local(value['q']);_AUDITED.add(key)
        return checked
    if isinstance(value,dict):
        if 'rows' in value and 'm' in value and isinstance(value['rows'],list) and value['rows']:
            rows=value['rows'];m=value['m']
            if isinstance(rows[0],list) and len(rows[0])==3 and all(type(x) is int for x in rows[0]):
                key=(m,tuple(map(tuple,rows)))
                if key not in _AUDITED:audit(rows,m);_AUDITED.add(key);checked+=1
        if 'q' in value and type(value['q']) is int:
            key=('completion',value['q'])
            if key not in _AUDITED:verify_completion(value['q']);_AUDITED.add(key)
        for v in value.values():checked+=audit_supports(v)
    elif isinstance(value,list):
        for v in value:checked+=audit_supports(v)
    return checked


def replay_orbit(d,threads):
    import numpy as np
    from ._engine.rational_state import ExactState
    from ._engine.rational_refinement import ExactMultiSplitState
    from ._engine.rational_arrays import qm,from_qm,Q
    from ._engine.tailored_completion import make_state
    if d['format']=='cw-refined-orbit-relations-v1':
        if d.get('joint'):
            state=ExactState(d['q'],d['rows'],d['m'])
        else:
            state=replay_orbit(read(proof_path(d['base_proof'])),threads) if 'base_proof' in d else make_state(d['q'],d['rows'],d['m'],exact=True)
        for coordinate in d['coordinates']:state=ExactMultiSplitState.split(state,coordinate)
    else:state=ExactState(d['q'],d['rows'],d['m'])
    for step in d['steps']:
        pair=step['pair'];assert len(pair)==2 and len(set(pair))==2 and set(pair)<={0,1,2}
        zeros=set(step.get('zero_patterns',[]));assert zeros<=set(state.zeros())
        keep=set(step['kept']);deleted=set(step['deleted'])
        assert not(keep&deleted or keep&zeros or deleted&zeros)
        assert keep|deleted|zeros==set(state.kept)
        if zeros:
            state.eliminate_exact([],dict(kept=sorted(set(state.kept)-zeros),deleted=[],bases={}),pair)
        G=state.pair_gram(pair) if deleted else []
        new=[[] for _ in range(3)];free=3-sum(pair);used=set()
        for I,patterns in enumerate(state.patterns):
            K=[j for j,H in enumerate(patterns) if H in keep]
            J=[j for j,H in enumerate(patterns) if H in deleted]
            for mode in range(3):new[mode].append(state.coefs[mode][I][:,K].copy())
            if not J:continue
            b=step['blocks'][str(I)];used.add(str(I))
            assert b['deleted']==[patterns[j] for j in J]
            assert set(b['basis'])<=keep and len(set(b['basis']))==len(b['basis'])
            B=[state.lookups[I][H] for H in b['basis']]
            C=np.array([[Q(x) for x in row] for row in b['coefficients']],dtype=object).reshape(len(B),len(J))
            assert qm(G[I][:,B])*qm(C)==qm(G[I][:,J]),('false rational relation',I)
            pos={old:j for j,old in enumerate(K)}
            dest=[pos[j] for j in B]
            new[free][I][:,dest]+=from_qm(qm(state.coefs[free][I][:,J])*qm(C).transpose())
        assert used==set(step['blocks'])
        state.kept=step['kept'];state.coefs=new;state.reindex()
        assert state.rank()==step['rank']
    assert state.rank()==d['rank']
    return state


def replay_quotient(path,d,threads):
    import numpy as np
    from flint import fmpq_mat
    from ._engine.quotient_rational_replay import reconstruct
    from ._engine.quotient_successive_replay import residue,coefficient_bound
    from ._engine.quotient_invariant_gram import representation
    if d.get('certificate_method')=='exact-single-factor-zero-norm':
        for h in d['history']:exact_proof(proof_path(h),threads)
        from ._engine.quotient_zero_factor_replay import verify_frozen
        verify_frozen(path);return
    metadata=read(proof_path(d['source']));q=metadata['q'];pair=tuple(d['pair'])
    _,_,orbits,blocks=representation(q,metadata['rows'],metadata['m'],metadata['groups'],math.prod((-1,-1,1)[i] for i in pair))
    assert json.loads(json.dumps(blocks))==metadata['blocks'],'Incorrect representation metadata'
    removed=set(d['deleted_orbits'])
    assert len(removed)==len(d['deleted_orbits'])
    assert sum(orbits[i]['size'] for i in removed)==d['savings']
    ids=[i for i,b in enumerate(blocks) if any(r['orbit'] in removed for r in b['records'])]
    assert set(map(str,ids))==set(d['relations'])
    history=[proof_path(h) for h in d.get('history',[])]
    for h in history:exact_proof(h,threads)
    if not history:
        matrices,_,_,_=reconstruct(metadata,ids,threads)
    else:
        from sympy import nextprime
        denominators=[1,1,1];magnitudes=[2,2,2]
        for h in history:
            prev=read(h);den,mag=coefficient_bound(h);free=3-sum(prev['pair'])
            denominators[free]*=den;magnitudes[free]*=1+prev['savings']*mag
        denominator=(denominators[pair[0]]*denominators[pair[1]])**2
        bound=denominator*4*len(metadata['rows'])**2*q**(10*metadata['m'])*(magnitudes[pair[0]]*magnitudes[pair[1]])**2
        modulus=1;prime=100000000;matrices=None
        while modulus<=2*bound:
            prime=int(nextprime(prime));current=residue(q,prime,history,pair,ids,denominator,threads)
            if matrices is None:matrices=[g.astype(object) for g in current]
            else:
                inv=pow(modulus,-1,prime)
                for g,r in zip(matrices,current):g+=modulus*(((r-g)%prime)*inv%prime)
            modulus*=prime
        for g in matrices:
            g[g>modulus//2]-=modulus
            assert all(abs(int(v))<=bound for v in g.flat)
    for i,G in zip(ids,matrices):
        relation=d['relations'][str(i)];B=relation['basis'];J=relation['deleted']
        assert J==[j for j,r in enumerate(blocks[i]['records']) if r['orbit'] in removed]
        assert not set(B)&set(J) and len(B)==len(set(B))
        C=fmpq_mat(relation['coefficients'])
        assert fmpq_mat(G[:,B].tolist())*C==fmpq_mat(G[:,J].tolist()),('false quotient relation',i)


def verify_z4(engine,exact,threads):
    """Z4-quotient units: structure and count audit, exact packet identity at sampled entries, orbit lemma;
    with exact=True the bundled relation certificate is replayed exactly over Q at each certified unit's q."""
    from ._engine import z4_checks
    from ._engine.z4_quotient import units,replay_document
    distinct={}
    for u in units(engine):distinct.setdefault((u.q,u.support_path,u.relations_path,u.input_character),u)
    out=[]
    for (q,_,relations,character),u in sorted(distinct.items()):
        rec=dict(q=q,input_character=character,unit_rank=str(u.rank),audit=z4_checks.audit(u))
        packet=z4_checks.packet_identity(u,samples=4,seed=q);packet.pop('records')
        assert packet['passed'],'Z4 packet identity fails'
        rec['exact_packet_entries']=packet
        rec['orbit_lemma']=z4_checks.orbit_lemma(u,samples=2,seed=q)
        if exact:
            start=time.monotonic();state=replay_orbit(replay_document(relations,q),threads)
            assert sorted(state.kept)==sorted(u.packet.kept) and state.rank()==u.packet.rank
            rec['relation_replay']=dict(exact=True,unquotiented_rank=str(state.rank()),seconds=time.monotonic()-start)
        out.append(rec)
    return out


def verify_strassen(engine):
    """S_q packets: support audit at load, exact local identity, count and exact sampled packet entries."""
    from ._engine.strassen_packet import packets,check
    distinct={}
    for p in packets(engine):distinct.setdefault((p.q,p.m,p.compression,tuple(p.rows)),p)
    return [check(p,samples=12,seed=p.q) for _,p in sorted(distinct.items(),key=lambda x:x[0][:2])]


def verify_sq_quotient(engine):
    """S_q quotient units: support, invariance, freeness, downsets, exact Burnside counts, orbit-index
    round trips and sampled exact unit entries at the unit's q; complete exact tensor of the same
    support and group at q = 1 through the unit's own coefficient reader."""
    from ._engine.sq_quotient import units,check,end_to_end,StrassenQuotientUnit
    distinct={}
    for u in units(engine):distinct.setdefault((u.q,u.m,tuple(u.support_rows),tuple(map(tuple,u.generators))),u)
    out=[]
    for (q,m,rows,gens),u in sorted(distinct.items(),key=lambda x:x[0][:2]):
        rec=check(u,samples=12,seed=q)
        rec['end_to_end_q1']=end_to_end(StrassenQuotientUnit(1,list(rows),m,[list(g) for g in gens]))
        assert rec['end_to_end_q1']['passed'],'S_q quotient unit fails the complete q=1 check'
        out.append(rec)
    return out


def verify_second_order(engine,small_q=2):
    """Second-order packets: support audit and rank at q, exact sampled entries of the full standard tensor at q;
    once per support, every coefficient of the twisted tensor at small_q and standard-coordinate random products."""
    from ._engine.second_order_packet import squares,packet
    from ._engine import second_order_checks as so
    distinct={}
    for x in squares(engine):distinct.setdefault((x.support_path,x.q),x)
    out=[];small={}
    for (path,q),x in sorted(distinct.items()):
        p=x.packet;cf=p.sup.d['closed_form']
        rec=dict(support=path,audit=so.audit(p,(cf['numerator_t_descending'],cf['denominator'])))
        rec['exact_packet_entries']=so.packet_entries(p,samples=6,seed=q)
        assert rec['exact_packet_entries']['passed'],'second-order packet entries fail'
        if path not in small:
            ps=packet(path,small_q)
            small[path]=dict(full_twisted_identity=so.full_twisted_identity(ps),standard_random=so.standard_random(ps,seed=small_q))
            assert small[path]['full_twisted_identity']['exact'] and small[path]['standard_random']['passed'],'second-order small-q identity fails'
            rec['small_q_checks']=small[path]
        out.append(rec)
    return out


def exact_proof(path,threads=1):
    path=Path(path);digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest in _EXACT:return
    d=read(path);fmt=d.get('format','')
    if fmt in ('cw-compact-orbit-relations-v1','cw-refined-orbit-relations-v1'):
        replay_orbit(d,threads)
    elif fmt in ('cw-quotient-original-orbit-rational-v1','cw-quotient-successive-stage-rational-v1'):
        replay_quotient(path,d,threads)
    elif fmt=='cw-quotient-successive-rational-v1':
        for h in d['proofs']:exact_proof(proof_path(h),threads)
    elif 'relations' in fmt or 'rational' in fmt:
        raise NotImplementedError(f'Unsupported exact proof format: {fmt}')
    _EXACT.add(digest)


def verify(n,*,exact=False,threads=1):
    if not __debug__:raise RuntimeError('Verification requires Python without -O')
    if not 1<=threads<=12:raise ValueError('threads must be between 1 and 12')
    start=time.monotonic();s=load(n)
    path=_resources.root()/f"proofs/{s.record['root_object']}.json"
    if read(path).get('format')=='graded-cw-square-v1':
        audit=s._engine.audit()
        return dict(n=str(s.n),rank=str(s.rank),
                    mode='Exact grading, balanced capacity, composition and threshold replay',
                    graded_construction=audit,sub_2_65=s.rank**20<s.n**53,
                    seconds=time.monotonic()-start,
                    proof_basis='Rational local identity, complete structural grading, exact selection DP, and hash-bound previously certified outer schemes. See docs/graded_cw.md.',
                    scope='Does not expand the enormous square tensor or evaluate its complete coefficient slot sums; --exact uses the same finite proof replay.')
    visited=set();supports=0;proofs=0
    def visit(p):
        nonlocal supports,proofs
        if p in visited:return
        visited.add(p);d=read(p);supports+=audit_supports(d)
        for ref in set(_resources.references(d)):visit(_resources.root()/ref)
        fmt=d.get('format','')
        if 'relations' in fmt or 'rational' in fmt:
            proofs+=1
            if exact:exact_proof(p,threads)
    visit(path)
    explicit=None
    if read(path).get('format')=='explicit-qcsr-square-v1':
        explicit=dict(random_evaluation_mod_2_31_minus_1=s._engine.random_check(trials=2))
        assert explicit['random_evaluation_mod_2_31_minus_1'],'Explicit scheme fails random evaluation'
        if exact:
            explicit['all_coefficients']=s._engine.exact_check()
            assert explicit['all_coefficients']['exact'],'Explicit scheme fails the exact coefficient check'
    z4=None
    from ._engine.z4_quotient import units as z4_units
    if z4_units(s._engine):
        z4=verify_z4(s._engine,exact,threads)
    from ._engine.strassen_packet import packets as strassen_packets
    strassen=verify_strassen(s._engine) if strassen_packets(s._engine) else None
    from ._engine.sq_quotient import units as sq_quotient_units
    sq_quotient=verify_sq_quotient(s._engine) if sq_quotient_units(s._engine) else None
    from ._engine.second_order_packet import squares as so_squares
    second_order=verify_second_order(s._engine) if so_squares(s._engine) else None
    rectangular=s._engine.audit() if read(path).get('format')=='exact-rectangular-recipe-v1' else None
    if rectangular is None and read(path).get('replacement_ordinary_recipes'):  # CW square with recipe remainders
        from ._engine.rectangular_square import Recipe
        rectangular=[Recipe(r,allow_rectangular=True).audit() for r in read(path)['replacement_ordinary_recipes']]
    from ._engine.gauged_z4_square import gauged_squares
    gsqs=gauged_squares(s._engine)
    if read(path).get('format')=='cw-z4-gauged-square-v1':
        gauged=s._engine.audit_deletions()
    elif gsqs:
        seen_g={}
        for g in gsqs:seen_g.setdefault((g.n,g.rank),g)
        gauged=[g.audit_deletions() for _,g in sorted(seen_g.items())]
    else:
        gauged=None
    queries=[]
    for factor in ('U','V','W'):
        for term,i,j in [(0,s.n-1,s.n-1),(s.rank-1,s.n-1,s.n-1)]:
            queries.append(str(s.coefficient(factor,term,i,j)))
    return dict(n=str(s.n),rank=str(s.rank),mode='exact reduction replay' if exact else 'integrity, support, count and coefficient checks',
                dependencies=len(visited),new_support_audits=supports,reduction_proofs=proofs,coefficient_queries=queries,
                sub_2_7=s.rank**10<s.n**27,**({'explicit_checks':explicit} if explicit else {}),**({'z4_quotient_checks':z4} if z4 else {}),**({'strassen_packet_checks':strassen} if strassen else {}),**({'strassen_quotient_checks':sq_quotient} if sq_quotient else {}),**({'rectangular_composition_checks':rectangular} if rectangular else {}),**({'second_order_packet_checks':second_order} if second_order else {}),**({'gauged_square_zero_factor_checks':gauged} if gauged else {}),seconds=time.monotonic()-start,
                proof_basis='Documented base identities and published primitive schemes; see docs/verification.md')
