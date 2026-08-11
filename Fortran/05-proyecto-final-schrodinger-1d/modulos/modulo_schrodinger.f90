MODULE modulo_schrodinger
        implicit none
contains

! -----------------------------------------------------!
!                                                      !
!  Método FDTD complejo explícito (con normalización)  !
!                                                      !
! -----------------------------------------------------!

SUBROUTINE resolver_fdtd(Nx,Nt,dx,dt,V,psi0,cada_n,archivo,x)

    implicit none
    integer,intent(in):: Nx,Nt,cada_n
    real(8),intent(in):: dx,dt
    real(8),intent(in):: V(Nx),psi0(Nx),x(Nx)
    character(*),intent(in):: archivo
    complex(16),allocatable:: psi(:,:)
    complex(16):: dtau,a,b,d
    real(8):: norma
    integer:: i,t

    allocate(psi(Nt,Nx))
    psi=(0.0d0,0.0d0)
    psi(1,:)=cmplx(psi0,0.0d0)

    dtau = cmplx(0.0d0, dt)

    do t = 1, Nt - 1
        do i = 2, Nx - 1
            a = (1.0d0 - 0.5d0 * dtau * V(i)) / (1.0d0 + 0.5d0 * dtau * V(i))
            b = 1.0d0 / (1.0d0 + 0.5d0 * dtau * V(i))
            d = dtau / (2.0d0 * dx**2)
            psi(t+1,i) = a * psi(t,i) + b * d * (psi(t,i+1) - 2.0d0 * psi(t,i) + psi(t,i-1))
        end do

        ! Normalización (solo del interior)
        norma = sum(abs(psi(t+1,2:Nx-1))**2) * dx
        psi(t+1,:) = psi(t+1,:) / sqrt(norma)
    end do

    open(unit=10,file=archivo,status="replace")
    do t = 1, Nt, cada_n
        write(10,*) t
        do i = 1, Nx
            write(10,*) x(i), abs(psi(t,i))**2
        end do
        write(10,*)
    end do
    close(10)

    deallocate(psi)
END SUBROUTINE resolver_fdtd


! -----------------------------------------------------!
!                                                      !
! Método de matrices (diagonalización del Hamiltoniano)!
!                                                      !
! -----------------------------------------------------!

SUBROUTINE resolver_matriz(Nx,dx,dt,V,psi0,Nt,cada_n,archivo,x)
        implicit none
        integer,intent(in):: Nx,Nt,cada_n
        real(8),intent(in):: dx,dt
        real(8),intent(in):: V(Nx),psi0(Nx),x(Nx)
        character(*),intent(in):: archivo
        integer:: N,i,j,t,info
        real(8),allocatable:: H(:,:),eigval(:),work(:)
        complex(16),allocatable:: eigvec(:,:),cs(:),psi_f(:)
        complex(16):: dtau
        real(8):: norma

        N=Nx-2
        allocate(H(N,N),eigval(N),work(3*N))
        allocate(eigvec(N,N),cs(N),psi_f(Nx))

        H=0.0d0
        do i= 1, N
                H(i,i)=1.0d0/dx**2+V(i+1)
                if(i<N)then
                        H(i,i+1)= -0.5d0/dx**2
                        H(i+1,i)= -0.5d0/dx**2
                end if
        end do

        call dsyev("V","U",N,H,N,eigval,work,3*N,info)
        do i=1, N
                cs(i)=sum(cmplx(H(:,i),0.0d0)*psi0(2:Nx-1))
        end do

        dtau=cmplx(0.0d0,dt)

        open(unit=11,file=archivo,status="replace")
        do t=1, Nt, cada_n
                psi_f= (0.0d0,0.0d0)
                do j= 1,N
                 do i= 2, Nx-1
                        psi_f(i)= psi_f(i)+cs(j)*cmplx(H(i-1,j),0.0d0)*exp(-eigval(j)*dtau)
                 end do
                end do
                norma= sum(abs(psi_f(2:Nx-1))**2)*dx
                psi_f = psi_f/sqrt(norma)
                write(11,*)t
                do i= 1, Nx
                 write(11,*) x(i), abs(psi_f(i))**2
                end do
                write(11,*)
                dtau= dtau+cmplx(0.0d0,dt*cada_n)
        end do
        close(11)
        deallocate(H,eigval,work,eigvec,cs,psi_f)

end SUBROUTINE resolver_matriz

!-----------------------------------------------------!
!                                                     !
!               Guardo el potencial                   !
!                                                     !
!-----------------------------------------------------!
SUBROUTINE guardo_pot(x,V,N,archivo)
        implicit none
        integer,intent(in):: N
        real(8),intent(in):: x(N), V(N)
        character(len=*),intent(in):: archivo
        integer:: i
        open(unit=12,file=archivo,status="replace")
        do i=1, N
                write(12,*) x(i), V(i)
        end do
        close(12)

end SUBROUTINE guardo_pot
end MODULE modulo_schrodinger
