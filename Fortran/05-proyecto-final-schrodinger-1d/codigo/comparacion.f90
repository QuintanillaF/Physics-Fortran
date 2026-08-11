program comparacion
        use modulo_schrodinger
        use modulo_leer
        implicit none
        
        integer:: Nx,Nt, cada_n,i
        real(8):: L,dx,dt
        integer:: nparam
        real(8),allocatable:: x(:), V(:),psi0(:),parametros(:)

        call leer_filas_reales("input.dat",parametros,nparam)

        if(nparam<5)then
                print*,"Error en los parametros"
                stop
        end if

        !Asigno
        Nx=int(parametros(1))
        Nt=int(parametros(2))
        dt=parametros(3)
        L=parametros(4)
        cada_n=int(parametros(5))

        !Asigno el espacio
        dx=L/(Nx-1)
        allocate(x(Nx),V(Nx),psi0(Nx))

        !Coordenadas espaciales
        do i=1, Nx
                x(i)=(i-1)*dx
        end do

        !Potencial
        V=-10000.0d0*exp(-(10.0d0*x-5.0d0)**2)

        psi0=sqrt(2.0d0)*sin(acos(-1.0d0)*x)

        call resolver_fdtd(Nx,Nt,dx,dt,V,psi0,cada_n,"salida_fdtd.dat",x)
        call resolver_matriz(Nx,dx,dt,V,psi0,Nt,cada_n,"salida_matriz.dat",x)
        call guardo_pot(x, V, Nx, "potencial.dat")

        deallocate(x,V,psi0)

end program comparacion
