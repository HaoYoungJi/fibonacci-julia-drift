import Std

/-!
Success at depth n+1 for a path with increments ±1.
The tail starts immediately after the departure step. All boundary hits
include equality. No independence or distribution is assumed.
-/
namespace Crossing

abbrev Path := Nat → Int
def tail (x : Path) : Path := fun i => x (i+1)

def Up (x : Path) (l u : Int) : Prop :=
  ∃ t, u ≤ x t ∧ ∀ i, i < t → l < x i
def Down (x : Path) (l u : Int) : Prop :=
  ∃ t, x t ≤ l ∧ ∀ i, i < t → x i < u

open Classical
noncomputable def bit (p : Prop) : Int := if p then 1 else 0

theorem split_exit {x : Path} {l u : Int} (h : l < u)
    (ex : ∃ t, x t ≤ l ∨ u ≤ x t) :
    bit (Up x l u) + bit (Down x l u) = 1 := by
  have disj : ¬(Up x l u ∧ Down x l u) := by
    rintro ⟨⟨i, hi, ai⟩, ⟨j, hj, aj⟩⟩
    by_cases a : i < j
    · have := aj i a
      omega
    by_cases b : j < i
    · have := ai j b
      omega
    have e : i = j := by omega
    subst j
    omega
  have first : ∀ t, (∀ i, i ≤ t → l < x i ∧ x i < u) ∨ Up x l u ∨ Down x l u := by
    intro t
    induction t with
    | zero =>
      by_cases a : x 0 ≤ l
      · exact .inr (.inr ⟨0, a, by intro i hi; omega⟩)
      by_cases b : u ≤ x 0
      · exact .inr (.inl ⟨0, b, by intro i hi; omega⟩)
      left
      intro i hi
      have e : i = 0 := by omega
      subst i
      omega
    | succ t ih =>
      rcases ih with stay | hit
      · by_cases a : x (t+1) ≤ l
        · exact .inr (.inr ⟨t+1, a, fun i hi => (stay i (by omega)).2⟩)
        by_cases b : u ≤ x (t+1)
        · exact .inr (.inl ⟨t+1, b, fun i hi => (stay i (by omega)).1⟩)
        left
        intro i hi
        by_cases e : i = t+1
        · subst i; omega
        exact stay i (by omega)
      · exact .inr hit
  obtain ⟨t, ht⟩ := ex
  rcases first t with stay | a | b
  · have := stay t (Nat.le_refl t)
    omega
  · have nb : ¬Down x l u := fun b => disj ⟨a,b⟩
    simp [bit,a,nb]
  · have na : ¬Up x l u := fun a => disj ⟨a,b⟩
    simp [bit,b,na]

theorem shift_up {x : Path} {l u : Int} (hl : l < x 0) (hu : x 0 < u) :
    Up x l u ↔ Up (tail x) l u := by
  constructor
  · rintro ⟨_ | t, h, f⟩
    · omega
    · exact ⟨t,h, fun i hi => f (i+1) (by omega)⟩
  · rintro ⟨t,h,f⟩
    refine ⟨t+1,h,?_⟩
    rintro (_ | i) hi
    · exact hl
    · exact f i (by omega)

noncomputable def vote (x : Path) (n k : Nat) : Int :=
  bit (Up x (x 0 + k - ((n : Int)+1)) (x 0 + k))

def total (f : Nat → Int) : Nat → Int
  | 0 => 0
  | n+1 => total f n + f n

theorem slide (f : Nat → Int) (n : Nat) :
    total (fun i => f (i+1)) n + f 0 = total f n + f n := by
  induction n with
  | zero => simp [total]
  | succ n ih => simp only [total]; omega

theorem total_eq (f g : Nat → Int) (n : Nat) (h : ∀ i, i < n → f i = g i) :
    total f n = total g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [total, ih (fun i hi => h i (by omega)), h n (by omega)]

noncomputable def potential (x : Path) (n : Nat) : Int :=
  total (fun i => vote x n (i+1)) n

theorem bounded (x : Path) (n : Nat) : 0 ≤ potential x n ∧ potential x n ≤ n := by
  have aux (k : Nat) : 0 ≤ total (fun i => vote x n (i+1)) k ∧
      total (fun i => vote x n (i+1)) k ≤ k := by
    induction k with
    | zero => simp [total]
    | succ k ih =>
      simp only [total]
      have b : 0 ≤ vote x n (k+1) ∧ vote x n (k+1) ≤ 1 := by
        unfold vote bit
        split <;> omega
      omega
  exact aux n

noncomputable def pos (x : Path) (n : Nat) : Int :=
  bit (Up (tail x) (x 0) (x 0 + ((n : Int)+1)))
noncomputable def neg (x : Path) (n : Nat) : Int :=
  bit (Down (tail x) (x 0 - ((n : Int)+1)) (x 0))

theorem up_now {x : Path} {l u : Int} (hu : u ≤ x 0) : bit (Up x l u) = 1 := by
  have h : Up x l u := ⟨0,hu,by intro i hi; omega⟩
  simp [bit,h]

theorem up_impossible {x : Path} {l u : Int} (hl : x 0 ≤ l) (hu : x 0 < u) :
    bit (Up x l u) = 0 := by
  have h : ¬Up x l u := by
    rintro ⟨_ | t, b, f⟩
    · omega
    · have := f 0 (by omega)
      omega
  simp [bit,h]


theorem one_step (x : Path) (n : Nat)
    (step : x 1 = x 0 + 1 ∨ x 1 = x 0 - 1)
    (ex : ∃ t, tail x t ≤ x 0 - ((n:Int)+1) ∨ x 0 ≤ tail x t) :
    x 1 - x 0 = pos x n - neg x n + potential x n - potential (tail x) n := by
  have x1 : tail x 0 = x 1 := rfl
  rcases step with a | a
  · have neg0 : neg x n = 0 := by
      have no : ¬Down (tail x) (x 0 - ((n:Int)+1)) (x 0) := by
        rintro ⟨_ | t,h,f⟩
        · omega
        · have := f 0 (by omega)
          omega
      simp [neg, bit, no]
    have p : potential x n = total (vote (tail x) n) n := by
      apply total_eq
      intro i hi
      unfold vote
      apply congrArg bit
      rw [shift_up (by omega) (by omega)]
      congr 1 <;> omega
    have z : vote (tail x) n 0 = 1 := by
      unfold vote; apply up_now; omega
    have last : vote (tail x) n n = pos x n := by
      unfold vote pos
      apply congrArg bit
      congr 1 <;> omega
    have s := slide (vote (tail x) n) n
    change potential (tail x) n + _ = _ at s
    omega
  · have pos0 : pos x n = 0 := by
      unfold pos
      apply up_impossible <;> omega
    have p : potential x n = total (fun i => vote (tail x) n (i+1+1)) n := by
      apply total_eq
      intro i hi
      unfold vote
      apply congrArg bit
      rw [shift_up (by omega) (by omega)]
      congr 1 <;> omega
    have first : vote (tail x) n 1 + neg x n = 1 := by
      unfold vote neg
      have e : tail x 0 + (↑(1:Nat) : Int) = x 0 := by omega
      rw [e]
      exact split_exit (by omega) ex
    have last : vote (tail x) n (n+1) = 0 := by
      unfold vote
      apply up_impossible <;> omega
    have s := slide (fun i => vote (tail x) n (i+1)) n
    change total (fun i => vote (tail x) n (i+1+1)) n + vote (tail x) n 1 =
      potential (tail x) n + vote (tail x) n (n+1) at s
    omega

def atTime (x : Path) (i : Nat) : Path := fun t => x (i+t)

theorem finite_path (x : Path) (n m : Nat)
    (step : ∀ i, x (i+1) = x i + 1 ∨ x (i+1) = x i - 1)
    (ex : ∀ i, ∃ t, tail (atTime x i) t ≤ x i - ((n:Int)+1) ∨
                     x i ≤ tail (atTime x i) t) :
    x m - x 0 = total (fun i => pos (atTime x i) n - neg (atTime x i) n) m +
      potential x n - potential (atTime x m) n := by
  induction m with
  | zero =>
    have e : atTime x 0 = x := by funext i; simp [atTime]
    simp [e,total]
  | succ m ih =>
    have h := one_step (atTime x m) n (step m) (ex m)
    have e : tail (atTime x m) = atTime x (m+1) := by
      funext i
      unfold tail atTime
      congr 1 <;> omega
    rw [e] at h
    change x (m+1) - x m = _ at h
    simp only [total]
    omega

#print axioms Crossing.one_step
#print axioms Crossing.finite_path
#print axioms Crossing.bounded
end Crossing
