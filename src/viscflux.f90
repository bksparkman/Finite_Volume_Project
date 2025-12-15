    subroutine sutherland(T, mu)
        implicit none
        real(8), intent(in)  :: T
        real(8), intent(out) :: mu
        real(8) :: mu_ref, T_ref, S
        
        mu_ref = 1.458d-6
        T_ref = 273.15d0
        S = 110.4d0
        
        mu = mu_ref * (T / T_ref)**1.5d0 * (T_ref + S) / (T + S)
        
    end subroutine sutherland